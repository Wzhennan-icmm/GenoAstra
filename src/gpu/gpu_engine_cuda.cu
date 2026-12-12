// CUDA engine of the nucmer GPU back end.
//
//  - Index: S, SA, ISA (32 or 48 bit), LCP, k-mer table copied once per
//    device.
//  - Matching: one GPU thread per query chunk (kernel k_match), outputs in a
//    per chunk slab, compacted on the device (k_gather_matches). The query
//    is processed in waves to bound memory.
//  - DP: one thread block per alignment (kernel k_dp). Small alignments use
//    32-thread blocks, large ones opts.dp_threads. Work memory is carved out
//    of a per device arena. Delta values are compacted on the device. Kernel
//    variants v0 / v1 / v2 (--gpu-dp-kernel), see sw_align_gpu_impl.hpp.
//
// All per call buffers use the stream ordered allocator, so that the many
// nucmer threads can use the same device concurrently (cudaMalloc when the
// device has no memory pools).
//
// Windows (WDDM driver model, also when the GPU is used from WSL 2): kernels
// have a run time limit (the watchdog resets the GPU after ~2 s, TDR), memory
// is often small and shared with the desktop, page locked memory is limited.
// The alignment launches are cut to a target duration (dp_planner), the
// matching calls and query sequences share a memory budget, page locked
// buffers fall back to ordinary memory, and a fatal error turns the device
// off (the back end continues on the CPU, with the same results).

#include <cuda_runtime.h>

#include <algorithm>
#include <chrono>
#include <fstream>
#include <mutex>
#include <map>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <vector>
#include <sys/stat.h>

#include "gpu_engine.hpp"

namespace mummer {
namespace gpu {

#define CUDA_CHECK(call)                                                \
  do {                                                                  \
    cudaError_t err__ = (call);                                         \
    if(err__ != cudaSuccess) {                                          \
      std::ostringstream os__;                                          \
      os__ << "CUDA error " << cudaGetErrorString(err__) << " (" << #call << ") at " << __FILE__ << ':' << __LINE__; \
      throw std::runtime_error(os__.str());                             \
    }                                                                   \
  } while(0)

int cuda_device_count() {
  int n = 0;
  if(cudaGetDeviceCount(&n) != cudaSuccess) {
    cudaGetLastError(); // clear
    return 0;
  }
  return n;
}

//
// Kernels
//
__global__ void __launch_bounds__(128) k_match(sa_index_view v, const char* P, int64_t Plen, int64_t chunk, int64_t c0, int64_t nc,
                        int min_len, int mem, int64_t budget, int64_t cap,
                        match3* slab, int* status, int64_t* counts) {
  const int64_t i = (int64_t)blockIdx.x * blockDim.x + threadIdx.x;
  if(i >= nc) return;
  const int64_t c = c0 + i;
  const int64_t a = c * chunk;
  int64_t       b = a + chunk;
  if(b > Plen) b = Plen;
  sa_algo    algo(v, budget);
  match_sink sink{ slab + i * cap, cap, 0 };
  int clean = 1;
  const int st = mem ? algo.mem_chunk(P, Plen, a, b, min_len, sink, clean) : algo.mam_chunk(P, Plen, a, b, min_len, sink);
  status[i] = st | (clean ? 0 : CHUNK_UNCLEAN);
  counts[i] = st == CHUNK_OK ? sink.count : 0;
}

// One block per chunk: copy the slab of chunk i to out + offsets[i]
__global__ void k_gather_matches(const match3* slab, int64_t cap, const int64_t* counts, const int64_t* offsets,
                                 int64_t nc, match3* out) {
  const int64_t i = blockIdx.x;
  if(i >= nc) return;
  const int64_t n = counts[i];
  const match3* src = slab + i * cap;
  match3*       dst = out + offsets[i];
  for(int64_t k = threadIdx.x; k < n; k += blockDim.x)
    dst[k] = src[k];
}

struct dp_desc {
  dp_problem p;
  dp_ws_dims d;
  int64_t    ws_off;
};

// Alignment kernel, one block per problem. FAST / ONCHIP select the variant (sw_align_gpu_impl.hpp): v0 <false, 0>,
// v1 <true, 0>, v2 <true, DP_ONCHIP_NODES> with ONCHIP * 78 bytes of dynamic shared memory. Thread 0 records the
// clock cycles of the block (statistics: which kinds of problems use the device time).
template<bool FAST, int ONCHIP>
__global__ void __launch_bounds__(256) k_dp(const dp_desc* descs, const int* order, int n, char* arena, const score_tables* T,
                     dp_result* results) {
  const int idx = blockIdx.x;
  if(idx >= n) return; // whole block
  const long long t0 = clock64();
  __shared__ int64_t smem64[MGPU_SMEM64];
  __shared__ int     smem32[64];
  extern __shared__ int64_t onchip_mem[];
  group_t g;
  g.rank   = threadIdx.x;
  g.size   = blockDim.x;
  g.smem64 = smem64;
  g.smem32 = smem32;
  const int     j = order[idx];
  const dp_desc d = descs[j];
  dp_workspace  w = dp_carve(arena + d.ws_off, d.d);
  if(ONCHIP > 0) {
    w.sm_vals = onchip_mem;
    w.sm_meta = reinterpret_cast<uint16_t*>(onchip_mem + 9 * ONCHIP);
  }
  dp_result     r;
  dp_result_clear(r);
  dp_run_v<FAST, ONCHIP>(g, d.p, *T, w, r);
  if(threadIdx.x == 0) {
    r.cycles = clock64() - t0;
    results[j] = r;
  }
}
static const size_t ONCHIP_BYTES = (size_t)DP_ONCHIP_NODES * (9 * sizeof(int64_t) + 3 * sizeof(uint16_t));

// Copy the delta values of job i (if any) to out + offsets[i]
__global__ void k_gather_delta(const dp_desc* descs, const dp_result* results, const int64_t* offsets, int n,
                               char* arena, int64_t* out) {
  const int i = blockIdx.x;
  if(i >= n) return;
  const dp_result& r = results[i];
  if(r.status != DP_OK || r.ndelta == 0 || (descs[i].p.m_o & dp::SEARCH_BIT)) return;
  const dp_workspace w = dp_carve(arena + descs[i].ws_off, descs[i].d);
  for(int64_t k = threadIdx.x; k < r.ndelta; k += blockDim.x)
    out[offsets[i] + k] = w.delta[k];
}

//
// Engine
//
namespace {

struct device_guard {
  int old;
  explicit device_guard(int d) {
    CUDA_CHECK(cudaGetDevice(&old));
    if(old != d) CUDA_CHECK(cudaSetDevice(d));
  }
  ~device_guard() { cudaSetDevice(old); }
};

// The GPU belongs to Windows and is used from WSL 2
bool running_in_wsl() {
  struct stat st;
  if(stat("/dev/dxg", &st) == 0) return true;
  std::ifstream f("/proc/sys/kernel/osrelease");
  std::string rel;
  std::getline(f, rel);
  return rel.find("icrosoft") != std::string::npos || rel.find("WSL") != std::string::npos;
}

int device_attr(cudaDeviceAttr a, int dev) {
  int v = 0;
  if(cudaDeviceGetAttribute(&v, a, dev) != cudaSuccess) {
    cudaGetLastError();
    return 0;
  }
  return v;
}

class cuda_engine : public engine {
  int          m_dev;
  std::string  m_name;
  device_caps  m_caps;
  double       m_clock_hz = 1e9;   // SM clock (dp_result::cycles)
  double       m_mem_fraction = 0.92;

  // Index
  sa_index_view m_view;   // device pointers
  std::vector<void*> m_index_allocs;
  char*        m_ref = nullptr;   // reference text (== m_view.S)
  score_tables* m_tables = nullptr;

  // Memory left to the matching calls and the query sequences, size of the alignment arena
  byte_budget  m_budget;
  int64_t      m_arena_limit = (int64_t)8 << 30;

  // Stream pool
  std::mutex                m_stream_mtx;
  std::vector<cudaStream_t> m_streams;

  // Query sequences for the DP: forward, reverse, bytes of the budget
  std::mutex m_query_mtx;
  std::map<int, std::tuple<char*, char*, int64_t>> m_queries;
  int        m_next_query = 0;

  // DP arena (only used by the DP server thread of this device)
  char*        m_arena = nullptr;
  size_t       m_arena_size = 0;
  cudaStream_t m_dp_stream = nullptr;
  dp_planner   m_plan;
  // Host buffers for the DP batches: page locked if possible
  dp_desc*   h_desc = nullptr;
  dp_result* h_res  = nullptr;
  size_t     h_cap  = 0;
  bool       h_pinned = false;
  bool       m_try_pinned = true;
  cudaEvent_t m_ev0 = nullptr, m_ev1 = nullptr;   // kernel time of the DP launches

  // A CUDA call failed: an out of memory error only fails this call, any other error turns the device off (the
  // context may be unusable after a kernel error, and the error repeats).
  [[noreturn]] void fail(cudaError_t err, const char* expr, int line) const {
    cudaGetLastError();
    std::ostringstream os;
    os << m_name << ": CUDA error " << cudaGetErrorString(err) << " (" << expr << ", line " << line << ')';
    if(err != cudaErrorMemoryAllocation) {
      std::string why = cudaGetErrorString(err);
      if(err == cudaErrorLaunchTimeout)
        why += " (the Windows display driver stopped a long GPU computation: TDR)";
      else if(err == cudaErrorNoKernelImageForDevice || err == cudaErrorInvalidDeviceFunction ||
              err == cudaErrorUnsupportedPtxVersion)
        why += " (nucmer was not compiled for this GPU: reinstall with the GPU detected, or set CUDA_ARCH)";
      else if(err == cudaErrorInsufficientDriver)
        why += " (the NVIDIA driver is older than this CUDA version: update the driver)";
      set_dead(why);
    }
    throw std::runtime_error(os.str());
  }
#define CUDA_TRY(call)                                                  \
  do {                                                                  \
    cudaError_t err__ = (call);                                         \
    if(err__ != cudaSuccess) fail(err__, #call, __LINE__);              \
  } while(0)

  // Device memory of a call: stream ordered allocator, or cudaMalloc / cudaFree (synchronous) without memory pools
  void dalloc(void** p, size_t n, cudaStream_t s) {
    if(m_caps.mem_pools) {
      const cudaError_t err = cudaMallocAsync(p, n, s);
      if(err == cudaSuccess) return;
      if(err != cudaErrorNotSupported) fail(err, "cudaMallocAsync", __LINE__);
      cudaGetLastError();
      m_caps.mem_pools = false;
    }
    CUDA_TRY(cudaStreamSynchronize(s));
    CUDA_TRY(cudaMalloc(p, n));
  }
  void dfree(void* p, cudaStream_t s) {
    if(!p) return;
    if(m_caps.mem_pools) {
      CUDA_TRY(cudaFreeAsync(p, s));
    } else {
      CUDA_TRY(cudaStreamSynchronize(s));
      CUDA_TRY(cudaFree(p));
    }
  }
  template<typename T>
  T* dalloc_n(size_t n, cudaStream_t s) {
    void* p = nullptr;
    dalloc(&p, n * sizeof(T), s);
    return (T*)p;
  }

  cudaStream_t get_stream() {
    std::lock_guard<std::mutex> lk(m_stream_mtx);
    if(!m_streams.empty()) {
      cudaStream_t s = m_streams.back();
      m_streams.pop_back();
      return s;
    }
    cudaStream_t s;
    CUDA_TRY(cudaStreamCreateWithFlags(&s, cudaStreamNonBlocking));
    return s;
  }
  void put_stream(cudaStream_t s) {
    std::lock_guard<std::mutex> lk(m_stream_mtx);
    m_streams.push_back(s);
  }

  template<typename T>
  T* upload(const T* host, size_t n) {
    T* d = nullptr;
    CUDA_TRY(cudaMalloc((void**)&d, std::max<size_t>(n, 1) * sizeof(T))); // valid pointer even if empty
    m_index_allocs.push_back(d);
    if(host && n > 0) CUDA_TRY(cudaMemcpy(d, host, n * sizeof(T), cudaMemcpyHostToDevice));
    return d;
  }

  // Memory to leave free: the desktop and the other programs share the GPU on Windows
  int64_t reserve(int64_t fr) const {
    return m_caps.kernel_timeout ? std::max<int64_t>((int64_t)512 << 20, fr / 10) : ((int64_t)256 << 20);
  }

public:
  explicit cuda_engine(int dev) : m_dev(dev) {
    device_guard g(dev);
    cudaDeviceProp prop;
    CUDA_CHECK(cudaGetDeviceProperties(&prop, dev));
    std::ostringstream os;
    os << "GPU" << dev << " " << prop.name << " (" << ((prop.totalGlobalMem + (1 << 29)) >> 30) << " GiB, sm_"
       << prop.major << prop.minor << ")";
    m_name = os.str();
    m_caps.kernel_timeout = device_attr(cudaDevAttrKernelExecTimeout, dev) != 0;
    m_caps.mem_pools      = device_attr(cudaDevAttrMemoryPoolsSupported, dev) != 0;
    const int khz = device_attr(cudaDevAttrClockRate, dev);
    if(khz > 0) m_clock_hz = 1000.0 * khz;
    // Keep freed memory in the stream ordered allocator pool
    if(m_caps.mem_pools) {
      cudaMemPool_t pool;
      if(cudaDeviceGetDefaultMemPool(&pool, dev) == cudaSuccess) {
        uint64_t threshold = UINT64_MAX;
        cudaMemPoolSetAttribute(pool, cudaMemPoolAttrReleaseThreshold, &threshold);
      }
      cudaGetLastError();
    }
    CUDA_TRY(cudaStreamCreateWithFlags(&m_dp_stream, cudaStreamNonBlocking));
    score_tables T;
    fill_score_tables(T);
    CUDA_TRY(cudaMalloc((void**)&m_tables, sizeof(T)));
    CUDA_TRY(cudaMemcpy(m_tables, &T, sizeof(T), cudaMemcpyHostToDevice));
  }

  ~cuda_engine() override {
    try {
      device_guard g(m_dev);
      cudaDeviceSynchronize();
      for(void* p : m_index_allocs) cudaFree(p);
      for(auto& q : m_queries) { cudaFree(std::get<0>(q.second)); cudaFree(std::get<1>(q.second)); }
      for(auto s : m_streams) cudaStreamDestroy(s);
      if(m_arena) cudaFree(m_arena);
      if(m_tables) cudaFree(m_tables);
      free_host();
      if(m_dp_stream) cudaStreamDestroy(m_dp_stream);
      if(m_ev0) cudaEventDestroy(m_ev0);
      if(m_ev1) cudaEventDestroy(m_ev1);
      cudaGetLastError();
    } catch(...) { }
  }

  std::string name() const override { return m_name; }
  device_caps caps() const override { return m_caps; }
  double cycles_per_second() const override { return m_clock_hz; }

  void setup(const options& opts) override {
    m_mem_fraction = opts.mem_fraction;
    const int ms = opts.max_kernel_ms < 0 ? (m_caps.kernel_timeout ? 250 : 0) : opts.max_kernel_ms;
    m_plan.set_target(ms / 1000.0);
  }

  size_t free_memory() const override {
    device_guard g(m_dev);
    size_t fr = 0, tot = 0;
    CUDA_TRY(cudaMemGetInfo(&fr, &tot));
    return fr;
  }

  void upload_index(const host_index& hi, const std::string& reference, bool full) override {
    device_guard g(m_dev);
    if((size_t)reference.size() != (size_t)hi.S_size)
      throw std::runtime_error("Reference / index size mismatch");
    const int64_t fr   = (int64_t)free_memory();
    const int64_t need = (int64_t)(full ? hi.device_bytes() : (size_t)hi.S_size + 16) + reserve(fr) + ((int64_t)64 << 20);
    if(need > fr) {
      std::ostringstream os;
      os << m_name << ": not enough memory for the " << (full ? "index" : "reference") << " (" << (need >> 20)
         << " MiB needed, " << (fr >> 20) << " MiB free)";
      throw gpu_memory_error(os.str());
    }
    const sa_index_view& h = hi.view;
    m_view = h;
    // Text, padded so that reads up to Slen + 8 are valid
    {
      char* d = upload<char>(nullptr, hi.S_size + 16);
      CUDA_TRY(cudaMemcpy(d, h.S, hi.S_size, cudaMemcpyHostToDevice));
      CUDA_TRY(cudaMemset(d + hi.S_size, '$', 16));
      m_view.S = d;
      m_ref    = d;
    }
    if(full) {
      if(h.is_small) {
        m_view.SA32  = upload(h.SA32, hi.SA_size);
        m_view.ISA32 = upload(h.ISA32, hi.SA_size);
        m_view.SA_lo = nullptr; m_view.SA_hi = nullptr; m_view.ISA_lo = nullptr; m_view.ISA_hi = nullptr;
      } else {
        m_view.SA_lo  = upload(h.SA_lo, hi.SA_size);
        m_view.SA_hi  = upload(h.SA_hi, hi.SA_size);
        m_view.ISA_lo = upload(h.ISA_lo, hi.SA_size);
        m_view.ISA_hi = upload(h.ISA_hi, hi.SA_size);
        m_view.SA32 = nullptr; m_view.ISA32 = nullptr;
      }
      m_view.LCPv  = upload(h.LCPv, hi.SA_size);
      m_view.M_idx = upload(hi.M_idx.data(), hi.M_idx.size());
      m_view.M_val = upload(hi.M_val.data(), hi.M_val.size());
      m_view.KMR   = upload(h.KMR, 2 * hi.KMR_size);
    } else {      // alignments only: no host pointer may reach a kernel
      m_view.SA32 = nullptr; m_view.ISA32 = nullptr;
      m_view.SA_lo = nullptr; m_view.SA_hi = nullptr; m_view.ISA_lo = nullptr; m_view.ISA_hi = nullptr;
      m_view.LCPv = nullptr; m_view.M_idx = nullptr; m_view.M_val = nullptr; m_view.KMR = nullptr;
    }
    // What is left: the alignment arena (40%), the matching calls and the query sequences (60%)
    const int64_t left   = (int64_t)free_memory();
    const int64_t usable = std::max<int64_t>(0, (int64_t)((double)left * m_mem_fraction) - reserve(left));
    m_arena_limit = std::max<int64_t>((int64_t)32 << 20, std::min<int64_t>(usable * 2 / 5, (int64_t)8 << 30));
    m_budget.init(std::max<int64_t>((int64_t)16 << 20, usable - m_arena_limit));
  }

  void match_chunks(const char* P, int64_t Plen, int64_t chunk, int64_t c0, int64_t c1,
                    int min_len, bool mem, int64_t budget, int64_t cap,
                    std::vector<int>& status, std::vector<match3>& out) override {
    device_guard g(m_dev);
    const int64_t nc_total = c1 - c0;
    status.resize(nc_total);
    if(nc_total <= 0) return;

    // Memory of the call: the query, the per chunk slab (64 MiB at most) and the compacted output (at most the
    // size of the slab). Smaller slabs when the budget is small.
    const int64_t chunk_bytes = cap * (int64_t)sizeof(match3);
    const int64_t fixed       = Plen + 16 + ((int64_t)1 << 20);
    int64_t       slab_bytes  = (int64_t)64 << 20;
    const int64_t total       = m_budget.total();
    if(fixed + 2 * slab_bytes > total) {
      slab_bytes = (total - fixed) / 2;
      if(slab_bytes < chunk_bytes)
        throw std::runtime_error(m_name + ": sequence too long for the GPU memory left by the index");
    }
    budget_lease lease(m_budget, fixed + 2 * slab_bytes);

    cudaStream_t s = get_stream();
    char*    dP = nullptr;
    match3*  dslab = nullptr;
    match3*  dout  = nullptr;
    int*     dstatus = nullptr;
    int64_t* dcounts = nullptr;
    int64_t* doffsets = nullptr;
    try {
      // Query: positions from the start of chunk c0 - 1 (left maximality
      // check) to the end (traversals may read up to the end of P).
      // Copy whole query: simpler, and P is needed up to Plen anyway.
      dP = dalloc_n<char>(Plen + 16, s);
      CUDA_TRY(cudaMemcpyAsync(dP, P, Plen, cudaMemcpyHostToDevice, s));
      CUDA_TRY(cudaMemsetAsync(dP + Plen, 0, 16, s));

      // Waves bounded by the slab memory
      int64_t wave = std::max<int64_t>(1, slab_bytes / chunk_bytes);
      wave = std::min(wave, nc_total);
      dslab    = dalloc_n<match3>(wave * cap, s);
      dstatus  = dalloc_n<int>(wave, s);
      dcounts  = dalloc_n<int64_t>(wave, s);
      doffsets = dalloc_n<int64_t>(wave, s);
      std::vector<int64_t> counts(wave), offsets(wave);
      size_t dout_cap = 0;

      for(int64_t w0 = 0; w0 < nc_total; w0 += wave) {
        const int64_t nc = std::min(wave, nc_total - w0);
        const int threads = 128;
        const int64_t blocks = (nc + threads - 1) / threads;
        k_match<<<blocks, threads, 0, s>>>(m_view, dP, Plen, chunk, c0 + w0, nc, min_len, mem ? 1 : 0, budget, cap,
                                           dslab, dstatus, dcounts);
        CUDA_TRY(cudaGetLastError());
        CUDA_TRY(cudaMemcpyAsync(status.data() + w0, dstatus, nc * sizeof(int), cudaMemcpyDeviceToHost, s));
        CUDA_TRY(cudaMemcpyAsync(counts.data(), dcounts, nc * sizeof(int64_t), cudaMemcpyDeviceToHost, s));
        CUDA_TRY(cudaStreamSynchronize(s));
        int64_t total_m = 0;
        for(int64_t i = 0; i < nc; ++i) { offsets[i] = total_m; total_m += counts[i]; }
        if(total_m == 0) continue;
        if((size_t)total_m > dout_cap) {
          dfree(dout, s);
          dout = nullptr;
          dout_cap = std::min<size_t>(std::max<size_t>(total_m, 2 * dout_cap), wave * cap);
          dout = dalloc_n<match3>(dout_cap, s);
        }
        CUDA_TRY(cudaMemcpyAsync(doffsets, offsets.data(), nc * sizeof(int64_t), cudaMemcpyHostToDevice, s));
        k_gather_matches<<<nc, 64, 0, s>>>(dslab, cap, dcounts, doffsets, nc, dout);
        CUDA_TRY(cudaGetLastError());
        const size_t old = out.size();
        out.resize(old + total_m);
        CUDA_TRY(cudaMemcpyAsync(out.data() + old, dout, total_m * sizeof(match3), cudaMemcpyDeviceToHost, s));
        CUDA_TRY(cudaStreamSynchronize(s));
      }
      dfree(dout, s);      dout = nullptr;
      dfree(dslab, s);     dslab = nullptr;
      dfree(dstatus, s);   dstatus = nullptr;
      dfree(dcounts, s);   dcounts = nullptr;
      dfree(doffsets, s);  doffsets = nullptr;
      dfree(dP, s);        dP = nullptr;
      CUDA_TRY(cudaStreamSynchronize(s));
    } catch(...) {
      if(!dead()) {     // out of memory: give the buffers back
        for(void* p : { (void*)dout, (void*)dslab, (void*)dstatus, (void*)dcounts, (void*)doffsets, (void*)dP })
          if(p) { m_caps.mem_pools ? cudaFreeAsync(p, s) : cudaFree(p); }
        cudaStreamSynchronize(s);
        cudaGetLastError();
      }
      put_stream(s);
      throw;
    }
    put_stream(s);
  }

  int upload_query(const char* fwd, const char* rev, int64_t Blen) override {
    device_guard g(m_dev);
    const int64_t bytes = 2 * (Blen + 2);
    if(!m_budget.try_acquire(bytes)) return -1;
    char *df = nullptr, *dr = nullptr;
    cudaStream_t s = get_stream();
    try {
      df = dalloc_n<char>(Blen + 2, s);
      dr = dalloc_n<char>(Blen + 2, s);
      CUDA_TRY(cudaMemcpyAsync(df, fwd, Blen + 2, cudaMemcpyHostToDevice, s));
      CUDA_TRY(cudaMemcpyAsync(dr, rev, Blen + 2, cudaMemcpyHostToDevice, s));
      CUDA_TRY(cudaStreamSynchronize(s));
    } catch(...) {
      m_budget.release(bytes);
      if(!dead()) {
        if(df) cudaFree(df);
        if(dr) cudaFree(dr);
        cudaGetLastError();
      }
      put_stream(s);
      throw;
    }
    put_stream(s);
    std::lock_guard<std::mutex> lk(m_query_mtx);
    const int id = m_next_query++;
    m_queries[id] = std::make_tuple(df, dr, bytes);
    return id;
  }

  void free_query(int slot) override {
    device_guard g(m_dev);
    std::tuple<char*, char*, int64_t> q;
    {
      std::lock_guard<std::mutex> lk(m_query_mtx);
      auto it = m_queries.find(slot);
      if(it == m_queries.end()) return;
      q = it->second;
      m_queries.erase(it);
    }
    // All the alignments of this query are done: the buffers can be freed
    // (stream ordered, no device wide synchronization).
    cudaStream_t s = get_stream();
    try {
      dfree(std::get<0>(q), s);
      dfree(std::get<1>(q), s);
      CUDA_TRY(cudaStreamSynchronize(s));
    } catch(...) {
      m_budget.release(std::get<2>(q));
      put_stream(s);
      throw;
    }
    m_budget.release(std::get<2>(q));
    put_stream(s);
  }

  void free_host() {
    if(h_pinned) {
      if(h_desc) cudaFreeHost(h_desc);
      if(h_res) cudaFreeHost(h_res);
    } else {
      delete[] h_desc;
      delete[] h_res;
    }
    h_desc = nullptr;
    h_res  = nullptr;
    h_cap  = 0;
  }

  void ensure_host(size_t n) {
    if(n <= h_cap) return;
    const size_t want = std::max(n, 2 * h_cap);
    free_host();
    void *a = nullptr, *b = nullptr;
    if(m_try_pinned && cudaMallocHost(&a, want * sizeof(dp_desc)) == cudaSuccess) {
      if(cudaMallocHost(&b, want * sizeof(dp_result)) == cudaSuccess) {
        h_desc = (dp_desc*)a;
        h_res  = (dp_result*)b;
        h_pinned = true;
        h_cap  = want;
        return;
      }
      cudaFreeHost(a);
    }
    // Page locked memory is limited (WSL): ordinary memory from now on
    cudaGetLastError();
    m_try_pinned = false;
    h_desc   = new dp_desc[want];
    h_res    = new dp_result[want];
    h_pinned = false;
    h_cap    = want;
  }

  void ensure_arena(size_t bytes) {
    if(bytes <= m_arena_size) return;
    if(m_arena) {
      CUDA_TRY(cudaStreamSynchronize(m_dp_stream));
      CUDA_TRY(cudaFree(m_arena));
      m_arena = nullptr;
      m_arena_size = 0;
    }
    // Grow geometrically to avoid frequent reallocations
    const size_t want = std::max(bytes, std::min<size_t>(2 * bytes, (size_t)m_arena_limit));
    if(cudaMalloc((void**)&m_arena, want) != cudaSuccess) {
      cudaGetLastError();
      CUDA_TRY(cudaMalloc((void**)&m_arena, bytes));
      m_arena_size = bytes;
    } else {
      m_arena_size = want;
    }
  }

  void run_dp(std::vector<dp_job*>& jobs, const options& opts, std::vector<launch_info>* log) override {
    device_guard g(m_dev);
    if(jobs.empty()) return;
    const size_t arena_limit = (size_t)m_arena_limit;

    // Resolve the query sequences
    std::vector<std::pair<char*, char*>> qs(jobs.size());
    {
      std::lock_guard<std::mutex> lk(m_query_mtx);
      for(size_t i = 0; i < jobs.size(); ++i) {
        const auto& q = m_queries.at(jobs[i]->query);
        qs[i] = { std::get<0>(q), std::get<1>(q) };
      }
    }

    size_t i0 = 0;
    while(i0 < jobs.size()) {
      // Build a sub batch fitting in the arena, and in the time target of the launches
      ensure_host(jobs.size());
      size_t  i1  = i0;
      int64_t off = 0;
      double  rect_sum = 0;
      const double rect_budget = m_plan.active() ? m_plan.budget() : 0;
      while(i1 < jobs.size()) {
        dp_job*   j = jobs[i1];
        dp_desc&  d = h_desc[i1 - i0];
        d.p    = j->prob;
        d.p.A0 = m_ref + j->a_off;
        d.p.B0 = j->dir ? qs[i1].second : qs[i1].first;
        d.d    = dp_workspace_dims(d.p, opts.dp_tb_cells);
        const int64_t b = (d.d.bytes() + 255) & ~(int64_t)255;
        const double  r = dp_planner::rect(d.p);
        if(i1 > i0 && ((size_t)(off + b) > arena_limit || (rect_budget > 0 && rect_sum + r > rect_budget))) break;
        d.ws_off = off;
        off += b;
        rect_sum += r;
        ++i1;
      }
      const int n = (int)(i1 - i0);
      ensure_arena(off);

      // Order: small problems first (32 threads per block)
      std::vector<int> order(n);
      int nsmall = 0;
      for(int k = 0; k < n; ++k) if(h_desc[k].d.dl_cap <= 66) order[nsmall++] = k;
      int nl = nsmall;
      for(int k = 0; k < n; ++k) if(h_desc[k].d.dl_cap > 66) order[nl++] = k;

      cudaStream_t s = m_dp_stream;
      const auto t0 = std::chrono::steady_clock::now();
      if(!m_ev0) {
        CUDA_TRY(cudaEventCreate(&m_ev0));
        CUDA_TRY(cudaEventCreate(&m_ev1));
      }
      dp_desc*   ddesc  = nullptr;
      dp_result* dres   = nullptr;
      int*       dorder = nullptr;
      int64_t*   ddelta = nullptr;
      int64_t*   ddoff  = nullptr;
      try {
      ddesc  = dalloc_n<dp_desc>(n, s);
      dres   = dalloc_n<dp_result>(n, s);
      dorder = dalloc_n<int>(n, s);
      CUDA_TRY(cudaMemcpyAsync(ddesc, h_desc, n * sizeof(dp_desc), cudaMemcpyHostToDevice, s));
      CUDA_TRY(cudaMemcpyAsync(dorder, order.data(), n * sizeof(int), cudaMemcpyHostToDevice, s));
      CUDA_TRY(cudaEventRecord(m_ev0, s));
      const int variant = opts.dp_kernel;
      if(nsmall > 0) {
        if(variant == DPK_V0) k_dp<false, 0><<<nsmall, 32, 0, s>>>(ddesc, dorder, nsmall, m_arena, m_tables, dres);
        else                  k_dp<true, 0><<<nsmall, 32, 0, s>>>(ddesc, dorder, nsmall, m_arena, m_tables, dres);
        ++launches;
      }
      if(n - nsmall > 0) {
        const int th = std::max(32, std::min(256, (opts.dp_threads + 31) / 32 * 32)); // <= launch bounds
        const int nl = n - nsmall;
        if(variant == DPK_V0)
          k_dp<false, 0><<<nl, th, 0, s>>>(ddesc, dorder + nsmall, nl, m_arena, m_tables, dres);
        else if(variant == DPK_V1)
          k_dp<true, 0><<<nl, th, 0, s>>>(ddesc, dorder + nsmall, nl, m_arena, m_tables, dres);
        else
          k_dp<true, DP_ONCHIP_NODES><<<nl, th, ONCHIP_BYTES, s>>>(ddesc, dorder + nsmall, nl, m_arena, m_tables, dres);
        ++launches;
      }
      CUDA_TRY(cudaGetLastError());
      CUDA_TRY(cudaEventRecord(m_ev1, s));
      CUDA_TRY(cudaMemcpyAsync(h_res, dres, n * sizeof(dp_result), cudaMemcpyDeviceToHost, s));
      CUDA_TRY(cudaStreamSynchronize(s));
      const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      float kernel_ms = 0;
      if(cudaEventElapsedTime(&kernel_ms, m_ev0, m_ev1) != cudaSuccess) { cudaGetLastError(); kernel_ms = 0; }

      // Deltas
      std::vector<int64_t> doff(n, 0);
      int64_t total = 0;
      double  cells = 0;
      for(int k = 0; k < n; ++k) {
        doff[k] = total;
        const dp_result& r = h_res[k];
        cells += (double)r.cells;
        if(r.status == DP_OK && !(h_desc[k].p.m_o & dp::SEARCH_BIT)) total += r.ndelta;
      }
      m_plan.update(rect_sum, cells, secs);
      std::vector<int64_t> hdelta(total);
      if(total > 0) {
        ddelta = dalloc_n<int64_t>(total, s);
        ddoff  = dalloc_n<int64_t>(n, s);
        CUDA_TRY(cudaMemcpyAsync(ddoff, doff.data(), n * sizeof(int64_t), cudaMemcpyHostToDevice, s));
        k_gather_delta<<<n, 64, 0, s>>>(ddesc, dres, ddoff, n, m_arena, ddelta);
        CUDA_TRY(cudaGetLastError());
        CUDA_TRY(cudaMemcpyAsync(hdelta.data(), ddelta, total * sizeof(int64_t), cudaMemcpyDeviceToHost, s));
        dfree(ddelta, s); ddelta = nullptr;
        dfree(ddoff, s);  ddoff = nullptr;
      }
      dfree(ddesc, s);  ddesc = nullptr;
      dfree(dres, s);   dres = nullptr;
      dfree(dorder, s); dorder = nullptr;
      CUDA_TRY(cudaStreamSynchronize(s));

      int64_t max_cycles = 0;
      for(int k = 0; k < n; ++k) {
        dp_job* j = jobs[i0 + k];
        j->res = h_res[k];
        if(j->res.cycles > max_cycles) max_cycles = j->res.cycles;
        if(j->res.status == DP_OK && !(h_desc[k].p.m_o & dp::SEARCH_BIT))
          j->delta.assign(hdelta.begin() + doff[k], hdelta.begin() + doff[k] + j->res.ndelta);
      }
      if(log) {
        launch_info li;
        li.n = n; li.nsmall = nsmall;
        li.t_start  = std::chrono::duration<double>(t0.time_since_epoch()).count();
        li.t_end    = std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
        li.kernel_s = kernel_ms / 1000.0;
        li.rect = rect_sum; li.cells = cells; li.delta_values = total;
        li.max_block_s = (double)max_cycles / m_clock_hz;
        log->push_back(li);
      }
      } catch(...) {
        if(!dead()) {     // out of memory: give the buffers back
          for(void* p : { (void*)ddesc, (void*)dres, (void*)dorder, (void*)ddelta, (void*)ddoff })
            if(p) { m_caps.mem_pools ? cudaFreeAsync(p, s) : cudaFree(p); }
          cudaStreamSynchronize(s);
          cudaGetLastError();
        }
        throw;
      }
      i0 = i1;
    }
  }
#undef CUDA_TRY
};

std::string version_text(int v) {
  std::ostringstream os;
  os << v / 1000 << '.' << (v % 1000) / 10;
  return os.str();
}

// nucmer --gpu-info: what the graphical interface and the installer show
std::string cuda_info() {
  std::ostringstream os;
  int rt = 0, drv = 0;
  cudaRuntimeGetVersion(&rt);
  cudaDriverGetVersion(&drv);
  cudaGetLastError();
  os << "gpu: cuda\n"
     << "cuda-runtime: " << version_text(rt) << '\n'
     << "cuda-driver: " << (drv > 0 ? version_text(drv) : std::string("none")) << '\n'
     << "wsl: " << (running_in_wsl() ? "yes" : "no") << '\n';
  int n = 0;
  const cudaError_t err = cudaGetDeviceCount(&n);
  if(err != cudaSuccess) {
    os << "devices: 0\n" << "error: " << cudaGetErrorName(err) << ": " << cudaGetErrorString(err) << '\n';
    cudaGetLastError();
    return os.str();
  }
  os << "devices: " << n << '\n';
  for(int i = 0; i < n; ++i) {
    cudaDeviceProp prop;
    if(cudaGetDeviceProperties(&prop, i) != cudaSuccess) {
      cudaGetLastError();
      os << "GPU" << i << ": ? | error " << cudaGetErrorString(cudaGetLastError()) << '\n';
      continue;
    }
    size_t fr = 0, tot = 0;
    std::string kernels = "ok";
    if(cudaSetDevice(i) == cudaSuccess && cudaMemGetInfo(&fr, &tot) == cudaSuccess) {
      // Kernels compiled for this GPU (native code, or PTX the driver can compile)?
      cudaFuncAttributes fa;
      const cudaError_t ke = cudaFuncGetAttributes(&fa, k_dp<false, 0>);
      if(ke != cudaSuccess) {
        kernels = std::string("error ") + cudaGetErrorName(ke);
      } else {
        std::ostringstream ks;
        ks << "ok (ptx " << fa.ptxVersion << ", binary " << fa.binaryVersion << ')';
        kernels = ks.str();
      }
    } else {
      kernels = std::string("error ") + cudaGetErrorName(cudaGetLastError());
    }
    cudaGetLastError();
    // PCI address: mumsyn pins each job to the CPUs next to its GPU (/sys/bus/pci/devices/ADDRESS/local_cpulist)
    char pci[32] = "?";
    if(cudaDeviceGetPCIBusId(pci, sizeof(pci), i) != cudaSuccess) { cudaGetLastError(); pci[0] = '?'; pci[1] = 0; }
    os << "GPU" << i << ": " << prop.name << " | cc " << prop.major << '.' << prop.minor << " | pci " << pci
       << " | memory " << (prop.totalGlobalMem >> 20) << " MiB | free " << (fr >> 20) << " MiB"
       << " | SMs " << device_attr(cudaDevAttrMultiProcessorCount, i)
       << " | kernel-timeout " << (device_attr(cudaDevAttrKernelExecTimeout, i) ? "yes" : "no")
       << " | memory-pools " << (device_attr(cudaDevAttrMemoryPoolsSupported, i) ? "yes" : "no")
       << " | kernels " << kernels << '\n';
  }
  return os.str();
}

} // namespace

std::unique_ptr<engine> make_cuda_engine(int device) {
  return std::unique_ptr<engine>(new cuda_engine(device));
}

// Register the CUDA engine with the back end at start up
namespace {
struct cuda_registrar {
  cuda_registrar() {
    cuda_hooks().make  = make_cuda_engine;
    cuda_hooks().count = cuda_device_count;
    cuda_hooks().info  = cuda_info;
  }
} cuda_registrar_instance;
} // namespace

} // namespace gpu
} // namespace mummer

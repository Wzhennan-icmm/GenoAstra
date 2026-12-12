// Internal interface between the device independent part of the GPU back
// end (gpu_backend.cc) and the device engines: CUDA (gpu_engine_cuda.cu)
// or host emulation (gpu_engine_host.cc).

#ifndef __MUMMER_GPU_ENGINE_HPP__
#define __MUMMER_GPU_ENGINE_HPP__

#include <vector>
#include <string>
#include <memory>
#include <cstdint>
#include <atomic>
#include <algorithm>
#include <mutex>
#include <condition_variable>
#include <stdexcept>

#include <mummer/gpu/sparseSA_gpu_impl.hpp>
#include <mummer/gpu/sw_align_gpu_impl.hpp>
#include <mummer/gpu/gpu_backend.hpp>

namespace mummer {
namespace gpu {

// Host copy of everything the device needs to know about the index.
struct host_index {
  sa_index_view view;   // host pointers
  // Sizes in elements of the arrays
  int64_t S_size;       // == view.Slen
  int64_t SA_size;      // == view.N
  int64_t KMR_size;     // number of pairs
  // M array converted to SoA
  std::vector<uint64_t> M_idx;
  std::vector<uint32_t> M_val;
  // Total bytes of the device copy
  size_t device_bytes() const;
};

// One alignment problem of a batch. Sequences are given as offsets:
//   A: offset in the reference text (A0 = ref + a_off)
//   B: query handle + direction
struct dp_job {
  int64_t     a_off;
  int         query;    // query slot id (see engine::upload_query)
  int         dir;      // 0 forward, 1 reverse complement
  dp_problem  prob;     // A0/B0 ignored (filled by engine)
  // Outputs
  dp_result            res;
  std::vector<int64_t> delta;
};

// Not enough device memory for the index: the back end then keeps the anchor matching on the CPU and uses the
// device for the alignments only (they need the reference text alone)
struct gpu_memory_error : public std::runtime_error {
  explicit gpu_memory_error(const std::string& w) : std::runtime_error(w) { }
};

// What matters to the scheduling about a device
struct device_caps {
  bool kernel_timeout = false; // kernels have a run time limit: GPUs of the Windows display driver model (WDDM),
                               // also when used from WSL 2 (Windows stops a GPU computation of more than ~2 s: TDR)
  bool mem_pools      = true;  // stream ordered allocator (cudaMallocAsync)
};

// Device memory left to the matching calls and to the query sequences once the index and the alignment arena are
// in place. The nucmer threads share it: a call waits for its part rather than over-committing the device (on
// Windows and WSL, over-committed memory spills to the system memory or makes the driver fail).
class byte_budget {
  std::mutex              m_mtx;
  std::condition_variable m_cv;
  int64_t                 m_total = INT64_MAX, m_avail = INT64_MAX;
public:
  void init(int64_t total) {
    std::lock_guard<std::mutex> lk(m_mtx);
    m_total = m_avail = std::max<int64_t>(total, 0);
  }
  int64_t total() {
    std::lock_guard<std::mutex> lk(m_mtx);
    return m_total;
  }
  // Wait for n bytes (a request larger than the whole budget waits for all of it); returns the bytes taken
  int64_t acquire(int64_t n) {
    std::unique_lock<std::mutex> lk(m_mtx);
    n = std::min(n, m_total);
    m_cv.wait(lk, [&]() { return m_avail >= n; });
    m_avail -= n;
    return n;
  }
  bool try_acquire(int64_t n) {
    std::lock_guard<std::mutex> lk(m_mtx);
    if(n > m_avail) return false;
    m_avail -= n;
    return true;
  }
  void release(int64_t n) {
    {
      std::lock_guard<std::mutex> lk(m_mtx);
      m_avail += n;
    }
    m_cv.notify_all();
  }
};

struct budget_lease {
  byte_budget& b;
  int64_t      n;
  budget_lease(byte_budget& b_, int64_t want) : b(b_), n(b_.acquire(want)) { }
  ~budget_lease() { b.release(n); }
};

// Size of the alignment kernel launches when kernels have a run time limit: a launch is cut so that it runs about
// target seconds, from the work estimated for each problem (its N x M rectangle, scaled by the measured fraction of
// the rectangle that the X-drop alignment really computes) and the measured speed of the device. Both estimates
// start pessimistic (the first launches are small), become pessimistic again at once when a launch is slower than
// expected, and relax slowly. Without a limit (target 0), the launches are only bounded by memory and the batch size.
class dp_planner {
  double m_target = 0;     // seconds
  double m_rate   = 2e8;   // cells per second
  double m_frac   = 1.0;   // computed cells / rectangle cells
public:
  void   set_target(double seconds) { m_target = seconds; }
  double target() const { return m_target; }
  bool   active() const { return m_target > 0; }
  // Rectangle cells per launch
  double budget() const { return m_target * m_rate / m_frac; }
  static double rect(const dp_problem& p) {
    int64_t N, M;
    dp_dims(p, N, M);
    return (double)std::max<int64_t>(N, 1) * (double)std::max<int64_t>(M, 1);
  }
  void update(double rect_sum, double cells, double seconds) {
    if(rect_sum > 0 && cells > 0) {
      const double f = std::min(1.0, cells / rect_sum);
      m_frac = f > m_frac ? f : 0.8 * m_frac + 0.2 * f;
    }
    if(seconds > 1e-3 && cells > 0) {
      const double r = cells / seconds;
      m_rate = r < m_rate ? r : 0.8 * m_rate + 0.2 * r;
    }
  }
};

// What a launch of the alignment kernels did (statistics, --gpu-stats / --profile)
struct launch_info {
  int     n = 0, nsmall = 0;    // problems, of which on the small problem (one warp) kernel
  double  t_start = 0;          // seconds (steady clock): host starts preparing the launch
  double  t_end = 0;            // results and deltas back on the host
  double  kernel_s = 0;         // device time of the kernels (CUDA events; host engine: computation time)
  double  rect = 0, cells = 0;  // N x M rectangles, nodes computed
  int64_t delta_values = 0;     // delta values copied back
  double  max_block_s = 0;      // longest problem (block cycles / clock rate)
};

class engine {
  mutable std::mutex        m_dead_mtx;
  mutable std::atomic<bool> m_dead{false};
  mutable std::string       m_dead_reason;
public:
  std::atomic<uint64_t> launches{0};      // alignment kernel launches (statistics)

  virtual ~engine() { }
  virtual std::string name() const = 0;
  virtual size_t free_memory() const = 0;
  virtual device_caps caps() const { return device_caps(); }
  // Options of the run, before upload_index
  virtual void setup(const options& opts) { }
  // Copy the index to the device (full), or only the reference text (enough for the alignments). Throws
  // gpu_memory_error if it does not fit.
  virtual void upload_index(const host_index& hi, const std::string& reference, bool full) = 0;

  // A fatal error happened on the device (e.g. a kernel stopped by the Windows watchdog, which leaves the CUDA
  // context unusable): nothing more is sent to it, the CPU does the rest.
  bool dead() const { return m_dead.load(); }
  std::string dead_reason() const {
    std::lock_guard<std::mutex> lk(m_dead_mtx);
    return m_dead_reason;
  }
  void set_dead(const std::string& why) const {
    std::lock_guard<std::mutex> lk(m_dead_mtx);
    if(!m_dead.load()) {
      m_dead_reason = why;
      m_dead = true;
    }
  }

  // Matching. Process chunks [c0, c1) where chunk c covers query
  // positions [c * chunk, min((c+1) * chunk, Plen)). status receives
  // one entry per chunk, out the matches of the CHUNK_OK chunks, in
  // chunk order. mem: false for MAM, true for MEM.
  virtual void match_chunks(const char* P, int64_t Plen, int64_t chunk, int64_t c0, int64_t c1,
                            int min_len, bool mem, int64_t budget, int64_t cap,
                            std::vector<int>& status, std::vector<match3>& out) = 0;

  // Query sequences for the DP. fwd and rev are 1-based (index 0 and
  // Blen+1 are '\0'). Returns a slot id, or -1 if the device has no memory
  // left for it (the alignments of this query are then computed on the CPU).
  virtual int  upload_query(const char* fwd, const char* rev, int64_t Blen) = 0;
  virtual void free_query(int slot) = 0;

  // Solve a batch of DP problems. One launch_info per kernel launch is appended to log if not null.
  virtual void run_dp(std::vector<dp_job*>& jobs, const options& opts, std::vector<launch_info>* log) = 0;
  // Unit of dp_result::cycles per second (CUDA: clock rate of the device; host engine: nanoseconds)
  virtual double cycles_per_second() const { return 1e9; }
};

std::unique_ptr<engine> make_host_engine(int id);

// The CUDA engine is linked in the nucmer executable (not in the shared
// library) and registers itself here at start up.
struct cuda_registry {
  std::unique_ptr<engine> (*make)(int device);
  int (*count)();
  std::string (*info)();   // nucmer --gpu-info
};
cuda_registry& cuda_hooks();

void fill_score_tables(score_tables& T);

// Workspace size (in bytes) needed by a DP problem
struct dp_ws_dims {
  int64_t dl_cap, diag_cap, tb_cap;
  MGPU_HD size_t bytes() const {
    return sizeof(int64_t) * 9 * dl_cap + sizeof(uint16_t) * 3 * dl_cap // vals + meta
      + sizeof(uint16_t) * tb_cap
      + sizeof(int64_t) * (2 * diag_cap + 1)    // diag_off + diag_lb
      + (diag_cap + 2)                           // path
      + sizeof(int64_t) * (diag_cap + 2)         // delta
      + 64;                                      // alignment slack
  }
};
inline dp_ws_dims dp_workspace_dims(const dp_problem& p, int64_t tb_limit) {
  int64_t N, M;
  dp_dims(p, N, M);
  if(N < 1) N = 1;
  if(M < 1) M = 1;
  const int64_t L = N < M ? N : M;
  dp_ws_dims d;
  d.dl_cap   = L + 2;
  d.diag_cap = N + M + 2;
  if(p.m_o & dp::SEARCH_BIT) {
    d.tb_cap = 0;
  } else {
    const double full = (double)(L + 1) * (double)(N + M + 1) + 1;
    d.tb_cap = full < (double)tb_limit ? (int64_t)full : tb_limit;
  }
  return d;
}

// Carve a dp_workspace out of a raw buffer (host or device address)
MGPU_HD inline dp_workspace dp_carve(char* base, const dp_ws_dims& d) {
  dp_workspace w;
  char* p = (char*)(((uintptr_t)base + 7) & ~(uintptr_t)7);
  w.vals = (int64_t*)p;   p += sizeof(int64_t) * 9 * d.dl_cap;
  w.diag_off = (int64_t*)p; p += sizeof(int64_t) * (d.diag_cap + 1);
  w.diag_lb  = (int64_t*)p; p += sizeof(int64_t) * d.diag_cap;
  w.delta    = (int64_t*)p; p += sizeof(int64_t) * (d.diag_cap + 2);
  w.meta     = (uint16_t*)p; p += sizeof(uint16_t) * 3 * d.dl_cap;
  w.tb       = (uint16_t*)p; p += sizeof(uint16_t) * d.tb_cap;
  w.path     = p;
  w.sm_vals  = nullptr;
  w.sm_meta  = nullptr;
  w.dl_cap   = d.dl_cap;
  w.tb_cap   = d.tb_cap;
  w.diag_cap = d.diag_cap;
  return w;
}

} // namespace gpu
} // namespace mummer

#endif // __MUMMER_GPU_ENGINE_HPP__

#include <algorithm>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstring>
#include <deque>
#include <fstream>
#include <future>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <unordered_map>

#include <mummer/gpu/gpu_backend.hpp>
#include <mummer/sw_align.hh>
#include <mummer/tigrinc.hh>
#include "gpu_engine.hpp"

namespace mummer {
namespace gpu {

size_t host_index::device_bytes() const {
  size_t b = S_size + 16;
  const size_t idx = view.is_small ? 4 : 6;
  b += 2 * idx * SA_size;           // SA + ISA
  b += SA_size;                     // LCP
  b += M_idx.size() * 12;           // M
  b += KMR_size * 8;                // KMR
  return b;
}

static const std::chrono::steady_clock::time_point& clock_origin() {
  static const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
  return t0;
}
double clock_s() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - clock_origin()).count();
}
static inline int64_t now_ns() {
  return std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - clock_origin()).count();
}
// steady clock seconds since its epoch (launch_info) -> seconds since clock_origin()
static inline double rel_s(double steady_s) {
  return steady_s - std::chrono::duration<double>(clock_origin().time_since_epoch()).count();
}

thread_counters& this_thread_counters() {
  static thread_local thread_counters c;
  return c;
}

void fill_score_tables(score_tables& T) {
  for(int m = 0; m < 4; ++m) {
    for(int i = 0; i < 26; ++i)
      for(int j = 0; j < 26; ++j)
        T.match[m][i][j] = sw_align::MATCH_SCORE[m][i][j];
    T.open_gap[m] = sw_align::OPEN_GAP_SCORE[m];
    T.cont_gap[m] = sw_align::CONT_GAP_SCORE[m];
    T.good[m]     = sw_align::GOOD_SCORE[m];
  }
}

namespace {
// Key of an alignment problem, for the cache of precomputed results
struct dp_key {
  int64_t  a_off, Astart, Aend, Bstart, Bend;
  uint32_t m_o;
  int32_t  dir, break_len, banding, matrix_type;
  bool operator==(const dp_key& r) const {
    return a_off == r.a_off && Astart == r.Astart && Aend == r.Aend && Bstart == r.Bstart && Bend == r.Bend &&
      m_o == r.m_o && dir == r.dir && break_len == r.break_len && banding == r.banding && matrix_type == r.matrix_type;
  }
};
struct dp_key_hash {
  size_t operator()(const dp_key& k) const {
    uint64_t h = 1469598103934665603ULL;
    auto mix = [&](uint64_t x) { h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2); };
    mix(k.a_off); mix(k.Astart); mix(k.Aend); mix(k.Bstart); mix(k.Bend);
    mix(((uint64_t)k.m_o << 32) | (uint32_t)k.dir);
    mix(((uint64_t)k.break_len << 32) | ((uint64_t)k.banding << 8) | (uint32_t)k.matrix_type);
    return h;
  }
};
struct dp_cached {
  bool                 target_reached;
  int64_t              Aend, Bend;
  std::vector<int64_t> delta;
};

struct waiter {
  std::mutex              m;
  std::condition_variable cv;
  int64_t                 remaining;
  explicit waiter(int64_t n) : remaining(n) { }
  void done() {
    std::lock_guard<std::mutex> lk(m);
    if(--remaining == 0) cv.notify_all();
  }
  void wait() {
    std::unique_lock<std::mutex> lk(m);
    cv.wait(lk, [&]() { return remaining == 0; });
  }
};

struct dp_request {
  dp_job  job;
  waiter* w;
  int64_t t_enq_ns = 0;   // submission
  int64_t est_ns   = 0;   // estimated device time (scheduling by work)
  double  dev_s    = 0;   // device time of the problem (block cycles / clock rate)
  int     dev      = -1;  // device that computed it
};

// Statistics by kind of alignment: source (0 on demand, 1 precomputed), mode (0 search, 1 with traceback), length
// of the shorter side, mean width of the anti-diagonals computed
const int    NLBIN = 6, NWBIN = 4;
const char*  LBIN_NAME[NLBIN] = { "<=64", "65-256", "257-1k", "1k-4k", "4k-16k", ">16k" };
const char*  WBIN_NAME[NWBIN] = { "<=32", "33-64", "65-128", ">128" };
inline int lbin(int64_t L) {
  return L <= 64 ? 0 : L <= 256 ? 1 : L <= 1024 ? 2 : L <= 4096 ? 3 : L <= 16384 ? 4 : 5;
}
inline int wbin(double w) { return w <= 32 ? 0 : w <= 64 ? 1 : w <= 128 ? 2 : 3; }
struct class_stats {
  std::atomic<uint64_t> n{0}, cells{0}, diags{0}, dev_ns{0}, rt_ns{0}, deltas{0}, w32{0}, w128{0}, max_dev_ns{0};
};
const int NCLASS = 2 * 2 * NLBIN * NWBIN;
inline int class_index(int src, int mode, int lb, int wb) { return ((src * 2 + mode) * NLBIN + lb) * NWBIN + wb; }

// Router and work estimates: classes by mode (search or not), half-log2 of N + M (the anti-diagonals at most) and of
// the shorter side. Running means (1/8 weight) of the device round trip, the CPU time and the device time.
const int NRB = 64;
struct route_class {
  std::atomic<uint64_t> n_gpu{0}, n_cpu{0}, gpu_ns{0}, cpu_ns{0}, dev_ns{0}, n_dev{0};
};
inline int hl2(int64_t x) {
  if(x < 1) x = 1;
  const int b = (int)std::floor(2.0 * std::log2((double)x));
  return std::min(NRB - 1, std::max(0, b));
}
inline void ema_update(std::atomic<uint64_t>& e, uint64_t x) {
  const uint64_t old = e.load(std::memory_order_relaxed);
  e.store(old == 0 ? std::max<uint64_t>(x, 1) : (uint64_t)((int64_t)old + ((int64_t)x - (int64_t)old) / 8),
          std::memory_order_relaxed);
}

} // namespace

struct query_ctx;

class backend_impl {
public:
  options                    m_opts;
  stats                      m_stats;
  host_index                 m_hi;
  const std::string&         m_reference;
  const char*                m_ref_base;
  int64_t                    m_ref_len;
  std::atomic<uint64_t>      m_rr{0};

  struct device_slot {
    std::unique_ptr<engine>  eng;
    std::thread              server;
    std::mutex               mtx;
    std::condition_variable  cv;
    std::deque<dp_request*>  queue;
    bool                     stop = false;
    std::atomic<int64_t>     pending{0};
    std::atomic<int64_t>     backlog_ns{0};     // estimated device time of the queued problems (schedule by work)
    std::atomic<bool>        reported{false};   // loss of the device reported
    // Statistics, written by the server thread only
    uint64_t                 batches = 0, launches = 0, jobs = 0, small_jobs = 0;
    double                   cells = 0, busy_s = 0, kernel_s = 0, first_s = -1, last_s = 0, queue_wait_s = 0;
    double                   max_block_s = 0;
    size_t                   max_queue = 0;
    std::vector<double>      busy_bins, cell_bins; // per second of the run: busy seconds, nodes computed
    std::vector<uint32_t>    job_bins;
  };
  std::vector<std::unique_ptr<device_slot>> m_devs;
  std::atomic<int>           m_lost{0};
  class_stats                m_classes[NCLASS];
  route_class                m_route[2 * NRB * NRB];
  std::atomic<uint64_t>      m_route_tick{0};
  double                     m_upload_s = 0;

  route_class& route_of(const dp_problem& p) {
    int64_t N, M;
    dp_dims(p, N, M);
    const int search = (p.m_o & dp::SEARCH_BIT) ? 1 : 0;
    return m_route[(search * NRB + hl2(N + M)) * NRB + hl2(std::min(N, M))];
  }
  // Estimated device time of a problem (ns): running mean of its class, or a guess from its size
  int64_t estimate_ns(const dp_problem& p) {
    route_class& rc = route_of(p);
    const uint64_t e = rc.dev_ns.load(std::memory_order_relaxed);
    if(e > 0) return (int64_t)e;
    int64_t N, M;
    dp_dims(p, N, M);
    return 20000 + 800 * (N + M);
  }
  // Statistics of a finished problem
  void account(int src, const dp_request& r, int64_t rt_ns);

  void make_engines();
  // A device turned itself off after a fatal error: say it once
  void report_dead();
  bool alive(size_t d) const { return !m_devs[d]->eng->dead(); }

  backend_impl(const options& opts, const ::mummer::mummer::sparseSA& sa, const std::string& reference);
  ~backend_impl();

  // Matching
  void find_matches(const char* P, size_t Plen, int min_len, match_kind kind, std::vector<::mummer::mummer::match_t>& out);

  // DP
  void server_loop(device_slot* d);
  void submit(std::vector<dp_request*>& reqs);
  int  align(query_ctx* q, const char* A0, long Astart, long& Aend, const char* B0, long Bstart, long& Bend,
             std::vector<long>& Delta, unsigned m_o, int break_len, int banding, int matrix_type);
};

struct query_ctx {
  backend_impl*                                       impl;
  const char*                                         Bfwd;
  long                                                Blen;
  std::unique_ptr<char[]>                             fwd, rev; // 1-based copies
  std::vector<int>                                    slots;    // query slot on each device
  std::unordered_map<dp_key, dp_cached, dp_key_hash>  cache;
};

static thread_local query_ctx* tl_query = nullptr;

static int align_hook_trampoline(void* ctx, const char* A0, long Astart, long& Aend,
                                 const char* B0, long Bstart, long& Bend,
                                 std::vector<long>& Delta, unsigned m_o,
                                 int break_len, int banding, int matrix_type) {
  query_ctx* q = static_cast<query_ctx*>(ctx);
  return q->impl->align(q, A0, Astart, Aend, B0, Bstart, Bend, Delta, m_o, break_len, banding, matrix_type);
}

//
// Construction
//
backend_impl::backend_impl(const options& opts, const ::mummer::mummer::sparseSA& sa, const std::string& reference)
  : m_opts(opts)
  , m_reference(reference)
  , m_ref_base(reference.data())
  , m_ref_len(reference.size())
{
  if(sa.K != 1 || !sa.hasSufLink || sa.hasChild || sa.sparseMult != 1)
    throw std::runtime_error("GPU back end only supports the nucmer index (K=1, suffix links, no child table)");
  if(sa.S + 0 != reference.data())
    throw std::runtime_error("GPU back end: suffix array not built on the reference sequence");

  sa_index_view& v = m_hi.view;
  v.S       = sa.S + 0;
  v.Slen    = sa.S.al_;
  v.N       = sa.N;
  v.logN    = sa.logN;
  v.NKm1    = sa.NKm1;
  v.is_small = sa.SA.is_small;
  if(sa.SA.is_small != sa.ISA.is_small)
    throw std::runtime_error("GPU back end: inconsistent SA / ISA");
  v.SA32   = sa.SA.is_small ? sa.SA.small.data() : nullptr;
  v.ISA32  = sa.ISA.is_small ? sa.ISA.small.data() : nullptr;
  v.SA_lo  = sa.SA.is_small ? nullptr : sa.SA.large.m_base32;
  v.SA_hi  = sa.SA.is_small ? nullptr : sa.SA.large.m_base16;
  v.ISA_lo = sa.ISA.is_small ? nullptr : sa.ISA.large.m_base32;
  v.ISA_hi = sa.ISA.is_small ? nullptr : sa.ISA.large.m_base16;
  v.LCPv   = sa.LCP.vec.data();
  m_hi.M_idx.resize(sa.LCP.M.size());
  m_hi.M_val.resize(sa.LCP.M.size());
  for(size_t i = 0; i < sa.LCP.M.size(); ++i) {
    m_hi.M_idx[i] = sa.LCP.M[i].idx;
    m_hi.M_val[i] = sa.LCP.M[i].val;
  }
  v.M_idx  = m_hi.M_idx.data();
  v.M_val  = m_hi.M_val.data();
  v.M_size = m_hi.M_idx.size();
  static_assert(sizeof(::mummer::mummer::saTuple_t) == 2 * sizeof(uint32_t), "saTuple_t layout");
  v.KMR           = reinterpret_cast<const uint32_t*>(sa.KMR.data());
  v.kMerTableSize = sa.hasKmer ? sa.kMerTableSize : 0;
  v.kMerSize      = sa.kMerSize;
  v.hasKmer       = sa.hasKmer;
  v.nucleotidesOnly = sa.nucleotidesOnly;
  m_hi.S_size   = v.Slen;
  m_hi.SA_size  = v.N;
  m_hi.KMR_size = sa.KMR.size();

  // Create the engines, upload the index in parallel on all devices. If the
  // index does not fit, the matching stays on the CPU and the devices only
  // get the reference text, for the alignments.
  auto upload = [this](bool full) {
    std::vector<std::future<void>> fs;
    for(auto& d : m_devs) {
      engine* e = d->eng.get();
      fs.push_back(std::async(std::launch::async, [this, e, full]() { e->upload_index(m_hi, m_reference, full); }));
    }
    std::exception_ptr first;
    for(auto& f : fs) {
      try { f.get(); } catch(...) { if(!first) first = std::current_exception(); }
    }
    if(first) std::rethrow_exception(first);
  };
  make_engines();
  const double tu0 = clock_s();
  try {
    upload(m_opts.match);
  } catch(gpu_memory_error& e) {
    if(!m_opts.match || !m_opts.extend) throw;
    std::cerr << "Warning: " << e.what() << ": the anchor matching runs on the CPU, the alignments on the GPU\n";
    m_opts.match = false;
    m_devs.clear();
    make_engines();
    upload(false);
  }
  m_upload_s = clock_s() - tu0;
  m_stats.upload_ns += (uint64_t)(m_upload_s * 1e9);

  if(m_opts.extend) {
    for(auto& d : m_devs) {
      device_slot* dp = d.get();
      d->server = std::thread([this, dp]() { server_loop(dp); });
    }
  }
}

void backend_impl::make_engines() {
  if(m_opts.emulate) {
    const size_t nemu = m_opts.devices.empty() ? 2 : m_opts.devices.size();
    for(size_t i = 0; i < nemu; ++i) {
      std::unique_ptr<device_slot> d(new device_slot);
      d->eng = make_host_engine(i);
      m_devs.push_back(std::move(d));
    }
  } else {
    if(!cuda_hooks().make)
      throw std::runtime_error("compiled without CUDA support");
    std::vector<int> ids = m_opts.devices;
    const int n = cuda_hooks().count();
    if(ids.empty()) {
      for(int i = 0; i < n; ++i) ids.push_back(i);
    }
    if(ids.empty())
      throw std::runtime_error("no CUDA device found");
    for(int id : ids) {
      if(id >= n) {
        std::ostringstream os;
        os << "invalid CUDA device " << id << " (" << n << " devices)";
        throw std::runtime_error(os.str());
      }
      std::unique_ptr<device_slot> d(new device_slot);
      d->eng = cuda_hooks().make(id);
      m_devs.push_back(std::move(d));
    }
  }
  for(auto& d : m_devs)
    d->eng->setup(m_opts);
}

void backend_impl::report_dead() {
  static std::mutex mtx;
  static bool       said_none = false;
  std::lock_guard<std::mutex> lk(mtx);
  std::ostringstream os;
  int alive_n = 0;
  for(auto& d : m_devs) {
    if(!d->eng->dead()) {
      ++alive_n;
      continue;
    }
    if(d->reported.exchange(true)) continue;
    ++m_lost;
    os << "Warning: " << d->eng->name() << " stopped working: " << d->eng->dead_reason() << '\n';
  }
  if(alive_n == 0 && !said_none) {
    said_none = true;
    os << "Warning: no GPU left, the rest runs on the CPU (the results are the same)\n";
  }
  std::cerr << os.str() << std::flush;
}

backend_impl::~backend_impl() {
  for(auto& d : m_devs) {
    {
      std::lock_guard<std::mutex> lk(d->mtx);
      d->stop = true;
    }
    d->cv.notify_all();
    if(d->server.joinable()) d->server.join();
  }
}

//
// Matching
//
// Sequential search on the CPU, carrying the state across chunk
// boundaries like the original algorithm. Start from scratch at position
// s (the CPU search state at s is known to be equivalent to a fresh
// start), output the matches at positions >= emit_from. Process chunk
// after chunk, starting with the chunk containing emit_from, and stop at
// the first chunk boundary where the state is equivalent to a fresh start
// and the GPU result of the following chunk is usable (ok(j) true).
// Returns the index of the first chunk not processed.
template<typename OK>
static int64_t host_replay(const sa_index_view& view, const char* P, int64_t Plen, int64_t chunk, int64_t nchunks,
                           int64_t s, int64_t c, int min_len, bool mem, OK ok,
                           std::vector<match3>& out) {
  const int64_t emit_from = c * chunk;
  sa_algo algo(view, 0);
  sa_algo::mam_state mam;
  sa_algo::mem_state mems;
  algo.mam_init(mam, s);
  algo.mem_init(mems, s);
  std::vector<match3> buf(std::max<int64_t>(64, chunk));
  int64_t j = c;
  while(j < nchunks) {
    const int64_t b = std::min((j + 1) * chunk, Plen);
    // Run up to b, growing the output buffer as needed. The output
    // buffer is large enough for one chunk of MAM. For MEM, on overflow
    // restart the chunk from a saved state.
    while(true) {
      const sa_algo::mam_state mam_save  = mam;
      const sa_algo::mem_state mems_save = mems;
      match_sink sink{ buf.data(), (int64_t)buf.size(), 0 };
      const int st = mem ? algo.mem_run(P, Plen, mems, b, emit_from, min_len, sink)
        : algo.mam_run(P, Plen, mam, b, emit_from, min_len, sink);
      if(st == CHUNK_OK) {
        out.insert(out.end(), buf.begin(), buf.begin() + sink.count);
        break;
      }
      mam = mam_save; mems = mems_save;
      buf.resize(buf.size() * 2);
    }
    ++j;
    const bool clean = mem ? mems.clean : true;
    if(j < nchunks && clean && ok(j)) break;
  }
  return j;
}

// Filter MAMs into MUMs. Same code as sparseSA::findMUM_each
static void mam_to_mum(std::vector<::mummer::mummer::match_t>& matches, std::vector<::mummer::mummer::match_t>& out) {
  struct by_ref {
    bool operator() (const ::mummer::mummer::match_t &a, const ::mummer::mummer::match_t &b) const {
      return (a.ref == b.ref) ? a.len > b.len : a.ref < b.ref;
    }
  };
  long currentright, dbright         = 0;
  bool ignorecurrent, ignoreprevious = false;
  std::sort(matches.begin(), matches.end(), by_ref());
  for(long i = 0; i < (long)matches.size(); i++) {
    ignorecurrent = false;
    currentright = matches[i].ref + matches[i].len - 1;
    if(dbright > currentright)
      ignorecurrent = true;
    else {
      if(dbright == currentright) {
        ignorecurrent = true;
        if(!ignoreprevious && matches[i-1].ref == matches[i].ref)
          ignoreprevious = true;
      }
      else {
        dbright = currentright;
      }
    }
    if(i > 0 && !ignoreprevious)
      out.push_back(matches[i-1]);
    ignoreprevious = ignorecurrent;
  }
  if(!ignoreprevious && !matches.empty())
    out.push_back(matches.back());
}

void backend_impl::find_matches(const char* P, size_t Plen_, int min_len, match_kind kind,
                                std::vector<::mummer::mummer::match_t>& final_out) {
  const int64_t Plen = Plen_;
  if(Plen <= 0) return;
  const bool mem = kind == MK_MAXMATCH;
  const int  ndev = m_devs.size();

  int64_t chunk = m_opts.chunk;
  if(chunk <= 0) {
    chunk = Plen / ((int64_t)ndev * 65536);
    chunk = std::max<int64_t>(128, std::min<int64_t>(2048, chunk));
  }
  const int64_t nchunks = (Plen + chunk - 1) / chunk;
  const int64_t budget  = std::max<int64_t>(m_opts.budget_factor * chunk, 1 << 16);
  const int64_t cap     = mem ? 4 * chunk : std::max<int64_t>(64, chunk / 4);

  m_stats.match_calls++;
  m_stats.match_positions += Plen;
  m_stats.match_chunks += nchunks;

  std::vector<int>     status(nchunks, CHUNK_BUDGET);
  std::vector<int64_t> counts(nchunks, 0);
  std::vector<match3>  out;

  // Split the chunks between the devices: big queries are spread over
  // all devices, small ones go to a single device (round robin). Devices
  // turned off by a fatal error are skipped: their part runs on the CPU.
  std::vector<int> live;
  for(int d = 0; d < ndev; ++d)
    if(alive(d)) live.push_back(d);
  const int nlive = live.size();
  const int64_t split_min = 4096;
  const int64_t tm0 = now_ns();
  try {
  if(nlive == 0) {
    throw std::runtime_error("no GPU left");
  } else if(nlive > 1 && nchunks >= split_min * nlive) {
    std::vector<std::vector<int>>    st(nlive);
    std::vector<std::vector<match3>> outs(nlive);
    std::vector<std::future<void>>   fs;
    for(int k = 0; k < nlive; ++k) {
      const int64_t c0 = nchunks * k / nlive, c1 = nchunks * (k + 1) / nlive;
      engine* e = m_devs[live[k]]->eng.get();
      fs.push_back(std::async(std::launch::async, [=, &st, &outs]() {
            e->match_chunks(P, Plen, chunk, c0, c1, min_len, mem, budget, cap, st[k], outs[k]);
          }));
    }
    std::exception_ptr first;
    for(auto& f : fs) {
      try { f.get(); } catch(...) { if(!first) first = std::current_exception(); }
    }
    if(first) std::rethrow_exception(first);
    for(int k = 0; k < nlive; ++k) {
      const int64_t c0 = nchunks * k / nlive;
      std::copy(st[k].begin(), st[k].end(), status.begin() + c0);
      out.insert(out.end(), outs[k].begin(), outs[k].end());
    }
  } else {
    const int d = live[(int)(m_rr++ % nlive)];
    m_devs[d]->eng->match_chunks(P, Plen, chunk, 0, nchunks, min_len, mem, budget, cap, status, out);
  }
  } catch(std::exception& e) {
    // Device failure (out of memory, or a fatal error that turned the
    // device off): everything is redone on the CPU
    const bool lost = std::any_of(live.begin(), live.end(), [this](int d) { return !alive(d); });
    static std::atomic<int> warned(0);
    if(lost || nlive == 0)
      report_dead();
    else if(warned++ < 5)
      std::cerr << "Warning: GPU matching failed (" << e.what() << "), using the CPU for this sequence\n";
    status.assign(nchunks, CHUNK_BUDGET);
    out.clear();
  }
  const int64_t tm1 = now_ns();
  m_stats.match_gpu_ns += tm1 - tm0;
  this_thread_counters().match_ns += tm1 - tm0;

  // Per chunk counts are recomputed from the output (matches are sorted
  // by query position, chunk = position / chunk)
  for(const auto& m : out)
    ++counts[m.query / chunk];

  // Offset of the first match of each chunk in out
  std::vector<int64_t> first(nchunks + 1, 0);
  for(int64_t c = 0; c < nchunks; ++c)
    first[c + 1] = first[c] + counts[c];

  // A GPU chunk result is usable if the chunk completed and the CPU
  // search state at the start of the chunk is equivalent to a fresh
  // start: the previous chunk ended in a clean state and the chunk does
  // not start on a suspicious k-mer.
  auto gpu_ok = [&](int64_t c) { return (status[c] & 7) == CHUNK_OK; };
  auto suspect = [&](int64_t c) { return c > 0 && suspect_start(P, Plen, c * chunk, m_hi.view.kMerSize); };
  auto start_ok_after_gpu = [&](int64_t c) { // state at start of c, if c - 1 was a GPU result
    return c == 0 || (!(status[c - 1] & CHUNK_UNCLEAN) && !suspect(c));
  };

  std::vector<::mummer::mummer::match_t> mams;
  std::vector<::mummer::mummer::match_t>& res = kind == MK_MUM ? mams : final_out;
  std::vector<match3> host_out;
  bool start_ok = true; // CPU state at the start of chunk c is a fresh start
  for(int64_t c = 0; c < nchunks; ) {
    if(start_ok && gpu_ok(c)) {
      for(int64_t i = first[c]; i < first[c + 1]; ++i)
        res.push_back(::mummer::mummer::match_t(out[i].ref, out[i].query, out[i].len));
      ++c;
      start_ok = c < nchunks && start_ok_after_gpu(c);
    } else {
      // Sequential replay on the CPU. If the state at the start of c is not
      // a fresh start, the previous chunk (a GPU result with a fresh
      // start) is replayed without output to rebuild the state.
      const int64_t s = start_ok ? c * chunk : (c - 1) * chunk;
      host_out.clear();
      const int64_t c2 = host_replay(m_hi.view, P, Plen, chunk, nchunks, s, c, min_len, mem,
                                     [&](int64_t j) { return gpu_ok(j) && !suspect(j); }, host_out);
      m_stats.match_deferred_chunks += c2 - c;
      for(const auto& m : host_out)
        res.push_back(::mummer::mummer::match_t(m.ref, m.query, m.len));
      c = c2;
      start_ok = true; // host_replay stops only on a clean, non suspect boundary
    }
  }
  if(kind == MK_MUM)
    mam_to_mum(mams, final_out);
  const int64_t tm2 = now_ns();
  m_stats.match_replay_ns += tm2 - tm1;
  this_thread_counters().replay_ns += tm2 - tm1;
}

//
// DP
//
void backend_impl::server_loop(device_slot* d) {
  std::vector<dp_request*>  batch;
  std::vector<dp_job*>      jobs;
  std::vector<launch_info>  log;
  const size_t              dev = std::find_if(m_devs.begin(), m_devs.end(),
                                               [d](const std::unique_ptr<device_slot>& x) { return x.get() == d; }) - m_devs.begin();
  const double              cps = d->eng->cycles_per_second();
  while(true) {
    batch.clear();
    {
      std::unique_lock<std::mutex> lk(d->mtx);
      d->cv.wait(lk, [&]() { return d->stop || !d->queue.empty(); });
      if(d->queue.empty() && d->stop) break;
      d->max_queue = std::max(d->max_queue, d->queue.size());
      while(!d->queue.empty() && (int64_t)batch.size() < m_opts.dp_batch) {
        batch.push_back(d->queue.front());
        d->queue.pop_front();
      }
    }
    const int64_t t_deq = now_ns();
    jobs.clear();
    for(auto r : batch) {
      jobs.push_back(&r->job);
      d->queue_wait_s += (t_deq - r->t_enq_ns) * 1e-9;
    }
    log.clear();
    if(d->eng->dead()) {
      for(auto j : jobs) j->res.status = DP_NOT_RUN;
    } else {
      try {
        d->eng->run_dp(jobs, m_opts, &log);
      } catch(std::exception& e) {
        static std::atomic<int> warned(0);
        if(d->eng->dead())
          report_dead();
        else if(warned++ < 5)
          std::cerr << "Warning: GPU alignment batch failed (" << e.what() << "), using the CPU\n";
        for(auto j : jobs) j->res.status = DP_NOT_RUN;
      }
    }
    // Statistics of the device
    ++d->batches;
    d->jobs += batch.size();
    for(const auto& li : log) {
      const double a = rel_s(li.t_start), b = rel_s(li.t_end);
      ++d->launches;
      d->small_jobs += li.nsmall;
      d->cells      += li.cells;
      d->busy_s     += b - a;
      d->kernel_s   += li.kernel_s;
      d->max_block_s = std::max(d->max_block_s, li.max_block_s);
      if(d->first_s < 0) d->first_s = a;
      d->last_s = std::max(d->last_s, b);
      // Spread the busy interval over the seconds of the run
      const size_t s1 = (size_t)std::max(0.0, b);
      if(d->busy_bins.size() <= s1) {
        d->busy_bins.resize(s1 + 1, 0);
        d->cell_bins.resize(s1 + 1, 0);
        d->job_bins.resize(s1 + 1, 0);
      }
      for(size_t k = (size_t)std::max(0.0, a); k <= s1; ++k) {
        const double lo = std::max(a, (double)k), hi = std::min(b, (double)k + 1);
        if(hi > lo) d->busy_bins[k] += hi - lo;
      }
      d->cell_bins[s1] += li.cells;
      d->job_bins[s1]  += li.n;
    }
    for(auto r : batch) {
      r->dev   = (int)dev;
      r->dev_s = (double)r->job.res.cycles / cps;
      d->backlog_ns -= r->est_ns;
    }
    d->pending -= batch.size();
    for(auto r : batch) r->w->done();
  }
}

void backend_impl::submit(std::vector<dp_request*>& reqs) {
  // Only the devices still working that hold the query sequence: none, and the requests are answered at once
  // (computed on the CPU by the caller).
  const size_t ndev = m_devs.size();
  std::vector<size_t> usable;
  for(size_t i = 0; i < ndev; ++i)
    if(alive(i) && tl_query->slots[i] >= 0) usable.push_back(i);
  if(usable.empty()) {
    for(auto r : reqs) {
      r->job.res.status = DP_NOT_RUN;
      r->w->done();
    }
    return;
  }
  const int64_t t_enq = now_ns();
  for(auto r : reqs) r->t_enq_ns = t_enq;
  const size_t nu = usable.size();
  std::vector<std::vector<dp_request*>> per(ndev);
  if(m_opts.schedule == 1) {
    // By work: each problem has an estimated device time; a single problem, or a batch too small to be worth
    // splitting, goes to the device expected to be free first (ties alternate); a large batch is spread longest
    // problem first, each to the device with the least estimated work (queued + already given)
    int64_t total = 0;
    for(auto r : reqs) { r->est_ns = estimate_ns(r->job.prob); total += r->est_ns; }
    std::vector<int64_t> load(ndev, 0);
    for(size_t i : usable) load[i] = m_devs[i]->backlog_ns.load();
    const size_t rr = (size_t)(m_rr++ % nu);
    auto least = [&]() {
      size_t best = usable[rr];
      for(size_t k = 0; k < nu; ++k) {
        const size_t i = usable[(rr + k) % nu];
        if(load[i] < load[best]) best = i;
      }
      return best;
    };
    if(nu == 1 || reqs.size() == 1 || total < 2000000) {   // < 2 ms of device time
      const size_t best = least();
      per[best] = reqs;
    } else {
      std::vector<size_t> idx(reqs.size());
      for(size_t k = 0; k < idx.size(); ++k) idx[k] = k;
      std::stable_sort(idx.begin(), idx.end(), [&](size_t a, size_t b) { return reqs[a]->est_ns > reqs[b]->est_ns; });
      for(size_t k : idx) {
        const size_t best = least();
        per[best].push_back(reqs[k]);
        load[best] += reqs[k]->est_ns;
      }
    }
  } else if(reqs.size() == 1 || nu == 1) {
    // gpu21: by number of queued problems, in contiguous blocks
    size_t best = usable[0];
    for(size_t i : usable)
      if(m_devs[i]->pending < m_devs[best]->pending) best = i;
    per[best] = reqs;
  } else {
    for(size_t i = 0; i < reqs.size(); ++i)
      per[usable[i * nu / reqs.size()]].push_back(reqs[i]);
  }
  for(size_t i = 0; i < ndev; ++i) {
    if(per[i].empty()) continue;
    device_slot* d = m_devs[i].get();
    d->pending += per[i].size();
    int64_t est = 0;
    for(auto r : per[i]) est += r->est_ns;
    d->backlog_ns += est;
    {
      std::lock_guard<std::mutex> lk(d->mtx);
      for(auto r : per[i]) {
        r->job.query = tl_query->slots[i];
        d->queue.push_back(r);
      }
    }
    d->cv.notify_one();
  }
}

void backend_impl::account(int src, const dp_request& r, int64_t rt_ns) {
  const dp_result& res = r.job.res;
  int64_t N, M;
  dp_dims(r.job.prob, N, M);
  const int    mode = (r.job.prob.m_o & dp::SEARCH_BIT) ? 0 : 1;
  const double w    = res.diags > 0 ? (double)res.cells / (double)res.diags : 0;
  class_stats& c    = m_classes[class_index(src, mode, lbin(std::min(N, M)), wbin(w))];
  const uint64_t dev_ns = (uint64_t)(r.dev_s * 1e9);
  c.n++;
  c.cells  += res.cells;
  c.diags  += res.diags;
  c.dev_ns += dev_ns;
  c.rt_ns  += rt_ns;
  c.deltas += res.ndelta;
  c.w32    += res.diags_w32;
  c.w128   += res.diags_w128;
  uint64_t m = c.max_dev_ns.load(std::memory_order_relaxed);
  while(dev_ns > m && !c.max_dev_ns.compare_exchange_weak(m, dev_ns)) { }
  route_class& rc = route_of(r.job.prob);
  ema_update(rc.dev_ns, dev_ns);
  rc.n_dev++;
}

static bool same_result(bool rv1, long Aend1, long Bend1, const std::vector<long>& D1, size_t d1start,
                        bool rv2, long Aend2, long Bend2, const std::vector<long>& D2) {
  if(rv1 != rv2 || Aend1 != Aend2 || Bend1 != Bend2) return false;
  if(D1.size() - d1start != D2.size()) return false;
  return std::equal(D2.begin(), D2.end(), D1.begin() + d1start);
}

int backend_impl::align(query_ctx* q, const char* A0, long Astart, long& Aend, const char* B0, long Bstart, long& Bend,
                        std::vector<long>& Delta, unsigned m_o, int break_len, int banding, int matrix_type) {
  if(A0 < m_ref_base || A0 >= m_ref_base + m_ref_len) return -1;
  dp_key k;
  k.a_off = A0 - m_ref_base;
  k.Astart = Astart; k.Aend = Aend; k.Bstart = Bstart; k.Bend = Bend;
  k.m_o = m_o; k.dir = B0 == q->Bfwd ? 0 : 1;
  k.break_len = break_len; k.banding = banding; k.matrix_type = matrix_type;

  bool    rv = false;
  int64_t rAend = 0, rBend = 0;
  const size_t dstart = Delta.size();

  thread_counters& tc = this_thread_counters();
  auto it = q->cache.find(k);
  if(it != q->cache.end()) {
    m_stats.dp_spec_hit++;
    tc.spec_hits++;
    rv = it->second.target_reached;
    rAend = it->second.Aend;
    rBend = it->second.Bend;
    if(~m_o & dp::SEARCH_BIT)
      Delta.insert(Delta.end(), it->second.delta.begin(), it->second.delta.end());
    q->cache.erase(it);
  } else {
    dp_problem p;
    p.A0 = A0; p.B0 = B0; p.Astart = Astart; p.Aend = Aend; p.Bstart = Bstart; p.Bend = Bend;
    p.m_o = m_o; p.break_len = break_len; p.banding = banding; p.matrix_type = matrix_type;
    int64_t N, M;
    dp_dims(p, N, M);
    if((double)N * (double)M < (double)m_opts.dp_min_cells) {
      m_stats.dp_cpu++;
      tc.small_cpu++;
      return -1;
    }
    // Router (--gpu-route): the result is the same on either side, only the time differs. 'auto' compares the
    // running means of the device round trip and of the CPU time for this kind of alignment; it starts on the
    // device, measures the CPU, then sends every 32nd alignment to the slower side to keep both means current.
    route_class& rc = route_of(p);
    bool on_cpu = m_opts.route == 1;
    if(m_opts.route == 2) {
      const uint64_t ng = rc.n_gpu.load(std::memory_order_relaxed), nc = rc.n_cpu.load(std::memory_order_relaxed);
      if(ng < 3) on_cpu = false;
      else if(nc < 3) on_cpu = true;
      else {
        const bool cpu_faster = rc.cpu_ns.load(std::memory_order_relaxed) < rc.gpu_ns.load(std::memory_order_relaxed);
        on_cpu = ((ng + nc) % 32 == 0) ? !cpu_faster : cpu_faster;
      }
    }
    if(on_cpu) {
      static thread_local sw_align::DiagonalMatrix Diag;
      sw_align::aligner cpu(break_len, banding, matrix_type);
      const int64_t t0 = now_ns();
      const bool crv = cpu.alignEngineCPU(A0, Astart, Aend, B0, Bstart, Bend, Delta, m_o, Diag);
      const int64_t dt = now_ns() - t0;
      m_stats.dp_route_cpu++;
      m_stats.dp_route_cpu_ns += dt;
      tc.route_cpu++;
      tc.route_cpu_ns += dt;
      rc.n_cpu++;
      ema_update(rc.cpu_ns, dt);
      return crv;
    }
    dp_request r;
    r.job.a_off = k.a_off;
    r.job.dir   = k.dir;
    r.job.prob  = p;
    waiter w(1);
    r.w = &w;
    std::vector<dp_request*> reqs{ &r };
    submit(reqs);
    w.wait();
    const int64_t rt = now_ns() - r.t_enq_ns;
    if(r.job.res.status != DP_OK) {
      m_stats.dp_fallback++;
      return -1;
    }
    m_stats.dp_gpu++;
    m_stats.dp_cells_gpu += r.job.res.cells;
    m_stats.dp_gpu_wait_ns += rt;
    tc.gpu_jobs++;
    tc.gpu_wait_ns += rt;
    rc.n_gpu++;
    ema_update(rc.gpu_ns, rt);
    account(0, r, rt);
    rv = r.job.res.target_reached;
    rAend = r.job.res.Aend;
    rBend = r.job.res.Bend;
    if(~m_o & dp::SEARCH_BIT)
      Delta.insert(Delta.end(), r.job.delta.begin(), r.job.delta.end());
  }

  if(m_opts.check) {
    static thread_local sw_align::DiagonalMatrix Diag;
    sw_align::aligner cpu(break_len, banding, matrix_type);
    long cAend = Aend, cBend = Bend;
    std::vector<long> cDelta;
    const bool crv = cpu.alignEngineCPU(A0, Astart, cAend, B0, Bstart, cBend, cDelta, m_o, Diag);
    if(!same_result(rv, rAend, rBend, Delta, dstart, crv, cAend, cBend, cDelta)) {
      if(m_stats.dp_check_fail++ < 10)
        std::cerr << "GPU check: alignment mismatch m_o=" << m_o << " A=" << Astart << ".." << Aend
                  << " B=" << Bstart << ".." << Bend << " gpu=(" << rv << ',' << rAend << ',' << rBend
                  << ") cpu=(" << crv << ',' << cAend << ',' << cBend << ")\n";
      Delta.resize(dstart);
      Delta.insert(Delta.end(), cDelta.begin(), cDelta.end());
      Aend = cAend; Bend = cBend;
      return crv;
    }
  }
  Aend = rAend;
  Bend = rBend;
  return rv;
}

//
// backend
//
backend::backend(const options& opts, const ::mummer::mummer::sparseSA& sa, const std::string& reference)
  : m_impl(new backend_impl(opts, sa, reference))
{ }

backend::~backend() { }

cuda_registry& cuda_hooks() {
  static cuda_registry r = { nullptr, nullptr, nullptr };
  return r;
}

bool backend::has_cuda() {
  return cuda_hooks().make != nullptr;
}

int backend::device_count() {
  return cuda_hooks().count ? cuda_hooks().count() : 0;
}

std::string backend::info() {
  if(!cuda_hooks().info)
    return "gpu: no (nucmer compiled without CUDA)\n";
  return cuda_hooks().info();
}

std::string backend::description() const {
  std::ostringstream os;
  for(size_t i = 0; i < m_impl->m_devs.size(); ++i)
    os << (i ? ", " : "") << m_impl->m_devs[i]->eng->name();
  return os.str();
}

const options& backend::opts() const { return m_impl->m_opts; }
stats& backend::get_stats() { return m_impl->m_stats; }

void backend::find_matches(const char* P, size_t Plen, int min_len, match_kind kind, std::vector<::mummer::mummer::match_t>& out) {
  m_impl->find_matches(P, Plen, min_len, kind, out);
}

void backend::begin_query(const char* Bseq, long Blen) {
  if(!m_impl->m_opts.extend) return;
  bool any = false;
  for(size_t i = 0; i < m_impl->m_devs.size(); ++i)
    any = any || m_impl->alive(i);
  if(!any) return;
  query_ctx* q = new query_ctx;
  q->impl = m_impl.get();
  q->Bfwd = Bseq;
  q->Blen = Blen;
  q->fwd.reset(new char[Blen + 2]);
  q->rev.reset(new char[Blen + 2]);
  memcpy(q->fwd.get() + 1, Bseq + 1, Blen);
  memcpy(q->rev.get() + 1, Bseq + 1, Blen);
  q->fwd[0] = q->fwd[Blen + 1] = '\0';
  q->rev[0] = q->rev[Blen + 1] = '\0';
  Reverse_Complement(q->rev.get(), 1, Blen); // Same as extendClusters
  // Query on each device still working, if it has memory left for it
  // (otherwise slot -1: the alignments of this query stay on the CPU)
  int nslots = 0;
  for(auto& d : m_impl->m_devs) {
    int slot = -1;
    if(!d->eng->dead()) {
      try {
        slot = d->eng->upload_query(q->fwd.get(), q->rev.get(), Blen);
      } catch(std::exception& e) {
        slot = -1;
        m_impl->report_dead();
      }
    }
    q->slots.push_back(slot);
    nslots += slot >= 0;
  }
  if(nslots == 0) {
    delete q;
    return;
  }
  tl_query = q;
  sw_align::thread_align_hook() = { align_hook_trampoline, q };
}

void backend::end_query() {
  query_ctx* q = tl_query;
  if(!q) return;
  sw_align::thread_align_hook() = { nullptr, nullptr };
  for(size_t i = 0; i < m_impl->m_devs.size(); ++i) {
    if(q->slots[i] < 0) continue;
    try {
      m_impl->m_devs[i]->eng->free_query(q->slots[i]);
    } catch(std::exception& e) {
      m_impl->report_dead();
    }
  }
  tl_query = nullptr;
  delete q;
}

void backend::speculate_syntenys(std::vector<spec_synteny>& syntenys, const ::mummer::postnuc::merge_syntenys& merger) {
  backend_impl& I = *m_impl;
  query_ctx*    q = tl_query;
  if(!q || !I.m_opts.speculate) return;
  const int break_len = merger.aligner.breakLen();
  const int banding   = merger.aligner.banding();
  const int matrix    = merger.aligner.matrixType();
  const long MAXL     = sw_align::MAX_ALIGNMENT_LENGTH;

  std::vector<dp_request>                       reqs;
  std::unordered_map<dp_key, int, dp_key_hash>  seen;

  auto add = [&](const char* A0, int dir, long eA, long targetA, long eB, long targetB, unsigned m_o) {
    // Same capping as merge_syntenys::extendForward
    bool overflow_flag = false, double_flag = false;
    const long ValA = targetA - eA + 1;
    const long ValB = targetB - eB + 1;
    if(ValA > MAXL) {
      targetA = eA + MAXL - 1;
      overflow_flag = true;
      m_o |= sw_align::OPTIMAL_BIT;
    }
    if(ValB > MAXL) {
      targetB = eB + MAXL - 1;
      if(overflow_flag) double_flag = true;
      else overflow_flag = true;
      m_o |= sw_align::OPTIMAL_BIT;
    }
    if(double_flag)
      m_o &= ~sw_align::SEQEND_BIT;
    if(A0 < I.m_ref_base || A0 >= I.m_ref_base + I.m_ref_len) return;
    dp_key k;
    k.a_off = A0 - I.m_ref_base;
    k.Astart = eA; k.Aend = targetA; k.Bstart = eB; k.Bend = targetB;
    k.m_o = m_o; k.dir = dir; k.break_len = break_len; k.banding = banding; k.matrix_type = matrix;
    dp_problem p;
    p.A0 = A0; p.B0 = nullptr; p.Astart = eA; p.Aend = targetA; p.Bstart = eB; p.Bend = targetB;
    p.m_o = m_o; p.break_len = break_len; p.banding = banding; p.matrix_type = matrix;
    int64_t N, M;
    dp_dims(p, N, M);
    if(N < 1 || M < 1) return;
    if((double)N * (double)M < (double)I.m_opts.spec_min_cells) return;
    if(!seen.insert({ k, (int)reqs.size() }).second) return;
    if(q->cache.count(k)) return;
    reqs.emplace_back();
    reqs.back().job.a_off = k.a_off;
    reqs.back().job.dir   = dir;
    reqs.back().job.prob  = p;
  };

  for(auto& s : syntenys) {
    auto& C = s.clusters;
    for(auto cit = C.begin(); cit != C.end(); ++cit) {
      if(cit->matches.empty()) continue;
      const int dir = cit->dirB == ::mummer::postnuc::FORWARD_CHAR ? 0 : 1;
      const auto& ms = cit->matches;
      for(size_t j = 0; j + 1 < ms.size(); ++j) {
        add(s.Aseq, dir, ms[j].sA + ms[j].len - 1, ms[j + 1].sA, ms[j].sB + ms[j].len - 1, ms[j + 1].sB,
            sw_align::FORWARD_ALIGN);
      }
      if(merger.DO_EXTEND) {
        long targetA = s.Alen, targetB = q->Blen;
        auto tcp = merger.forwardTargetCluster(C, cit, targetA, targetB);
        unsigned m_o = sw_align::FORWARD_ALIGN;
        if(tcp == C.end()) {
          m_o |= sw_align::OPTIMAL_BIT;
          if(merger.TO_SEQEND)
            m_o |= sw_align::SEQEND_BIT;
        }
        const auto& last = ms.back();
        add(s.Aseq, dir, last.sA + last.len - 1, targetA, last.sB + last.len - 1, targetB, m_o);
      }
    }
  }
  if(reqs.empty()) return;

  waiter w(reqs.size());
  std::vector<dp_request*> ptrs;
  ptrs.reserve(reqs.size());
  for(auto& r : reqs) { r.w = &w; ptrs.push_back(&r); }
  const int64_t t0 = now_ns();
  I.submit(ptrs);
  w.wait();
  const int64_t dt = now_ns() - t0;
  thread_counters& tc = this_thread_counters();
  I.m_stats.spec_wait_ns += dt;
  tc.spec_wait_ns += dt;
  tc.spec_jobs += reqs.size();

  I.m_stats.dp_spec += reqs.size();
  for(auto& kv : seen) {
    dp_request& r = reqs[kv.second];
    if(r.job.res.status != DP_OK) { I.m_stats.spec_cpu++; continue; }
    I.account(1, r, 0);
    I.m_stats.dp_cells_gpu += r.job.res.cells;
    dp_cached c;
    c.target_reached = r.job.res.target_reached;
    c.Aend  = r.job.res.Aend;
    c.Bend  = r.job.res.Bend;
    c.delta = std::move(r.job.delta);
    q->cache.emplace(kv.first, std::move(c));
  }
}

static const char* KERNEL_NAME[3] = { "v0 (gpu21)", "v1", "v2 (on-chip anti-diagonals)" };
static const char* ROUTE_NAME[3]  = { "gpu", "cpu", "auto" };
static const char* SCHED_NAME[2]  = { "count", "work" };

std::string backend::stats_text() const {
  const backend_impl& I = *m_impl;
  const stats&        s = I.m_stats;
  std::ostringstream  os;
  os << "GPU stats: match calls " << s.match_calls << ", positions " << s.match_positions
     << ", chunks " << s.match_chunks << " (" << s.match_deferred_chunks << " re-run on CPU)\n"
     << "GPU stats: alignments on GPU " << s.dp_gpu << ", precomputed " << s.dp_spec
     << " (used " << s.dp_spec_hit << "), small on CPU " << s.dp_cpu
     << ", GPU fallback to CPU " << s.dp_fallback << ", GPU cells " << s.dp_cells_gpu;
  if(I.m_opts.check)
    os << ", check failures " << s.dp_check_fail;
  uint64_t launches = 0;
  for(auto& d : I.m_devs) launches += d->eng->launches;
  os << '\n' << "GPU stats: alignment kernel launches " << launches;
  if(!I.m_opts.match) os << ", anchor matching on the CPU (index too large for the GPU)";
  if(I.m_lost) os << ", devices lost " << I.m_lost;
  os << '\n';

  // gpu26: where the time goes
  auto sec = [](uint64_t ns) { return (double)ns * 1e-9; };
  auto ms  = [](uint64_t ns, uint64_t n) { return n ? (double)ns * 1e-6 / (double)n : 0.0; };
  os << std::fixed << std::setprecision(1);
  os << "GPU stats: kernel " << KERNEL_NAME[std::max(0, std::min(2, I.m_opts.dp_kernel))]
     << ", on-demand route " << ROUTE_NAME[std::max(0, std::min(2, I.m_opts.route))]
     << ", device schedule " << SCHED_NAME[std::max(0, std::min(1, I.m_opts.schedule))]
     << ", index upload " << I.m_upload_s << " s\n";
  os << "GPU stats: thread time: matching on the devices " << sec(s.match_gpu_ns) << " s, on the host "
     << sec(s.match_replay_ns) << " s; on-demand alignments on the devices " << s.dp_gpu << " waited "
     << sec(s.dp_gpu_wait_ns) << " s (" << std::setprecision(3) << ms(s.dp_gpu_wait_ns, s.dp_gpu)
     << " ms each)" << std::setprecision(1) << ", routed to the CPU " << s.dp_route_cpu << " took "
     << sec(s.dp_route_cpu_ns) << " s (" << std::setprecision(3) << ms(s.dp_route_cpu_ns, s.dp_route_cpu)
     << " ms each)" << std::setprecision(1) << "; waiting for precomputed batches " << sec(s.spec_wait_ns) << " s\n";
  for(size_t k = 0; k < I.m_devs.size(); ++k) {
    const auto& d = *I.m_devs[k];
    const double span = d.first_s >= 0 ? d.last_s - d.first_s : 0;
    os << "GPU stats: " << d.eng->name() << ": busy " << d.busy_s << " s (kernels " << d.kernel_s << " s) of "
       << span << " s from first to last launch (" << std::setprecision(0) << (span > 0 ? 100 * d.busy_s / span : 0)
       << "%)" << std::setprecision(1) << ", " << d.batches << " batches, " << d.launches << " launches, "
       << d.jobs << " alignments (" << d.small_jobs << " small), " << std::setprecision(3)
       << (d.jobs ? 1e3 * d.queue_wait_s / d.jobs : 0) << " ms mean queue wait, longest alignment "
       << 1e3 * d.max_block_s << " ms" << std::setprecision(1) << ", largest queue " << d.max_queue
       << ", last done at " << d.last_s << " s\n";
  }
  // Device time by kind of alignment
  uint64_t total_dev = 0;
  std::vector<std::pair<uint64_t, int>> order;
  for(int c = 0; c < NCLASS; ++c) {
    const uint64_t t = I.m_classes[c].dev_ns.load();
    total_dev += t;
    if(I.m_classes[c].n.load() > 0) order.push_back({ t, c });
  }
  std::sort(order.rbegin(), order.rend());
  if(!order.empty()) {
    os << "GPU stats: device time of the alignments " << sec(total_dev) << " s; by kind (top "
       << std::min<size_t>(8, order.size()) << " of " << order.size() << ", source / mode / shorter side / mean width):\n";
    for(size_t k = 0; k < order.size() && k < 8; ++k) {
      const int c = order[k].second;
      const class_stats& cs = I.m_classes[c];
      const int wb = c % NWBIN, lb = (c / NWBIN) % NLBIN, mode = (c / (NWBIN * NLBIN)) % 2, src = c / (NWBIN * NLBIN * 2);
      const uint64_t n = cs.n.load();
      os << "GPU stats:   " << (src ? "precomputed" : "on-demand") << ' ' << (mode ? "traceback" : "search")
         << " L " << LBIN_NAME[lb] << " width " << WBIN_NAME[wb] << ": " << std::setprecision(1)
         << (total_dev ? 100.0 * cs.dev_ns.load() / total_dev : 0) << "%, " << n << " alignments, "
         << std::setprecision(3) << ms(cs.dev_ns.load(), n) << " ms device each";
      if(src == 0) os << ", " << ms(cs.rt_ns.load(), n) << " ms round trip";
      os << std::setprecision(0) << ", " << (n ? (double)cs.diags.load() / n : 0) << " anti-diagonals" << '\n';
      os << std::setprecision(1);
    }
  }
  return os.str();
}

void backend::print_stats() const {
  std::cerr << stats_text() << std::flush;
}

bool backend::write_profile(const std::string& prefix) const {
  const backend_impl& I = *m_impl;
  bool ok = true;
  {
    std::ofstream f(prefix + ".dp_classes.tsv");
    f << "#source\tmode\tshorter_side\tmean_width\talignments\tnodes\tanti_diagonals\tdiagonals_le32"
         "\tdiagonals_33_128\tdevice_s\tdevice_share\tmean_device_ms\tmax_device_ms\tround_trip_s"
         "\tmean_round_trip_ms\tdelta_values\n";
    uint64_t total = 0;
    for(int c = 0; c < NCLASS; ++c) total += I.m_classes[c].dev_ns.load();
    f << std::fixed;
    for(int c = 0; c < NCLASS; ++c) {
      const class_stats& cs = I.m_classes[c];
      const uint64_t n = cs.n.load();
      if(!n) continue;
      const int wb = c % NWBIN, lb = (c / NWBIN) % NLBIN, mode = (c / (NWBIN * NLBIN)) % 2, src = c / (NWBIN * NLBIN * 2);
      f << (src ? "precomputed" : "on_demand") << '\t' << (mode ? "traceback" : "search") << '\t' << LBIN_NAME[lb]
        << '\t' << WBIN_NAME[wb] << '\t' << n << '\t' << cs.cells.load() << '\t' << cs.diags.load() << '\t'
        << cs.w32.load() << '\t' << cs.w128.load() << '\t' << std::setprecision(6) << cs.dev_ns.load() * 1e-9
        << '\t' << std::setprecision(4) << (total ? (double)cs.dev_ns.load() / total : 0) << '\t'
        << std::setprecision(4) << cs.dev_ns.load() * 1e-6 / n << '\t' << cs.max_dev_ns.load() * 1e-6 << '\t'
        << std::setprecision(6) << cs.rt_ns.load() * 1e-9 << '\t' << std::setprecision(4)
        << (src == 0 ? cs.rt_ns.load() * 1e-6 / n : 0.0) << '\t' << cs.deltas.load() << '\n';
    }
    ok = ok && f.good();
  }
  {
    std::ofstream f(prefix + ".devices.tsv");
    f << "#device\tsecond\tbusy_s\talignments\tnodes\n" << std::fixed << std::setprecision(4);
    for(size_t k = 0; k < I.m_devs.size(); ++k) {
      const auto& d = *I.m_devs[k];
      for(size_t t = 0; t < d.busy_bins.size(); ++t)
        if(d.busy_bins[t] > 0 || d.job_bins[t] > 0)
          f << d.eng->name() << '\t' << t << '\t' << d.busy_bins[t] << '\t' << d.job_bins[t] << '\t'
            << std::setprecision(0) << d.cell_bins[t] << std::setprecision(4) << '\n';
    }
    ok = ok && f.good();
  }
  return ok;
}

} // namespace gpu
} // namespace mummer

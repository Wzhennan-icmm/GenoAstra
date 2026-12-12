// Host emulation of a GPU engine. Runs exactly the same portable
// algorithm code as the CUDA kernels (with a group of one thread). Used to
// validate the GPU code path on machines without a GPU, and as the
// engine of a build without CUDA.
//
// For the tests of the scheduling (no effect otherwise), the emulated device
// can be given the constraints of a GPU of Windows / WSL:
//   MUMMER_GPU_EMU_MEM=SIZE      device memory (e.g. 300M): the index may not
//                                fit, the matching calls and the query
//                                sequences share what is left
//   MUMMER_GPU_EMU_TIMEOUT=1     kernels have a run time limit: alignment
//                                launches are cut (--gpu-kernel-ms)
//   MUMMER_GPU_EMU_FAIL=KIND:N   the N-th call of KIND (match, dp, query)
//                                fails and turns the device off, like a
//                                kernel stopped by the Windows watchdog
//   MUMMER_GPU_EMU_ONCHIP=small  kernel v2 with an on-chip capacity of 8
//                                nodes, so that the rolling anti-diagonals
//                                move between the two memories very often
//
// dp_result::cycles of the emulated kernels are nanoseconds.

#include <chrono>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <map>
#include <sstream>
#include <thread>
#include "gpu_engine.hpp"

namespace mummer {
namespace gpu {

namespace {

int64_t env_size(const char* name, int64_t def) {
  const char* v = getenv(name);
  if(!v || !*v) return def;
  char* end;
  double x = strtod(v, &end);
  switch(*end) {
  case 'k': case 'K': x *= 1024.0; break;
  case 'm': case 'M': x *= 1024.0 * 1024.0; break;
  case 'g': case 'G': x *= 1024.0 * 1024.0 * 1024.0; break;
  default: break;
  }
  return (int64_t)x;
}

class host_engine : public engine {
  int                 m_id;
  const host_index*   m_hi  = nullptr;
  const std::string*  m_ref = nullptr;
  score_tables        m_tables;
  std::mutex          m_mtx;
  std::map<int, std::pair<const char*, const char*>> m_queries;
  std::map<int, int64_t> m_query_bytes;
  int                 m_next = 0;

  // Emulated constraints
  int64_t             m_mem;            // device memory (0: unlimited)
  device_caps         m_caps;
  byte_budget         m_budget;
  dp_planner          m_plan;
  std::string         m_fail_kind;
  int64_t             m_fail_at = 0;
  std::atomic<int64_t> m_calls_match{0}, m_calls_dp{0}, m_calls_query{0};

  void maybe_fail(const char* kind, std::atomic<int64_t>& calls) {
    if(dead()) throw std::runtime_error(name() + ": device off");
    if(m_fail_kind == kind && ++calls == m_fail_at) {
      set_dead("emulated device failure");
      throw std::runtime_error(name() + ": emulated device failure (" + kind + ")");
    }
  }

public:
  explicit host_engine(int id) : m_id(id) {
    fill_score_tables(m_tables);
    m_mem = env_size("MUMMER_GPU_EMU_MEM", 0);
    m_caps.kernel_timeout = env_size("MUMMER_GPU_EMU_TIMEOUT", 0) != 0;
    const char* oc = getenv("MUMMER_GPU_EMU_ONCHIP");
    m_onchip_small = oc && !strcmp(oc, "small");
    const char* f = getenv("MUMMER_GPU_EMU_FAIL");
    if(f && strchr(f, ':')) {
      m_fail_kind.assign(f, strchr(f, ':') - f);
      m_fail_at = atoll(strchr(f, ':') + 1);
    }
  }

  std::string name() const override {
    std::ostringstream os;
    os << "CPU emulation #" << m_id;
    return os.str();
  }
  size_t free_memory() const override { return m_mem > 0 ? (size_t)m_mem : (size_t)1 << 40; }
  device_caps caps() const override { return m_caps; }

  void setup(const options& opts) override {
    const int ms = opts.max_kernel_ms < 0 ? (m_caps.kernel_timeout ? 250 : 0) : opts.max_kernel_ms;
    m_plan.set_target(ms / 1000.0);
  }

  void upload_index(const host_index& hi, const std::string& reference, bool full) override {
    if(m_mem > 0) {
      const int64_t need = full ? (int64_t)hi.device_bytes() : hi.S_size + 16;
      if(need > m_mem) {
        std::ostringstream os;
        os << name() << ": not enough memory for the " << (full ? "index" : "reference") << " (" << (need >> 20)
           << " MiB needed, " << (m_mem >> 20) << " MiB free)";
        throw gpu_memory_error(os.str());
      }
      m_budget.init((m_mem - need) * 3 / 5);
    }
    m_hi  = &hi;
    m_ref = &reference;
  }

  void match_chunks(const char* P, int64_t Plen, int64_t chunk, int64_t c0, int64_t c1,
                    int min_len, bool mem, int64_t budget, int64_t cap,
                    std::vector<int>& status, std::vector<match3>& out) override {
    maybe_fail("match", m_calls_match);
    // Same memory accounting as the CUDA engine (query, slab, output)
    const int64_t chunk_bytes = cap * (int64_t)sizeof(match3);
    const int64_t fixed       = Plen + 16 + ((int64_t)1 << 20);
    int64_t       slab_bytes  = (int64_t)64 << 20;
    if(fixed + 2 * slab_bytes > m_budget.total()) {
      slab_bytes = (m_budget.total() - fixed) / 2;
      if(slab_bytes < chunk_bytes)
        throw std::runtime_error(name() + ": sequence too long for the GPU memory left by the index");
    }
    budget_lease lease(m_budget, fixed + 2 * slab_bytes);
    status.resize(c1 - c0);
    std::vector<match3> buf(cap);
    for(int64_t c = c0; c < c1; ++c) {
      const int64_t a = c * chunk;
      const int64_t b = std::min(a + chunk, Plen);
      sa_algo    algo(m_hi->view, budget);
      match_sink sink{ buf.data(), cap, 0 };
      int        clean = 1;
      const int  st = mem ? algo.mem_chunk(P, Plen, a, b, min_len, sink, clean) : algo.mam_chunk(P, Plen, a, b, min_len, sink);
      status[c - c0] = st | (clean ? 0 : CHUNK_UNCLEAN);
      if(st == CHUNK_OK)
        out.insert(out.end(), buf.begin(), buf.begin() + sink.count);
    }
  }

  int upload_query(const char* fwd, const char* rev, int64_t Blen) override {
    maybe_fail("query", m_calls_query);
    const int64_t bytes = 2 * (Blen + 2);
    if(!m_budget.try_acquire(bytes)) return -1;
    std::lock_guard<std::mutex> lk(m_mtx);
    const int id = m_next++;
    m_queries[id] = { fwd, rev };
    m_query_bytes[id] = bytes;
    return id;
  }
  void free_query(int slot) override {
    std::lock_guard<std::mutex> lk(m_mtx);
    auto it = m_query_bytes.find(slot);
    if(it != m_query_bytes.end()) {
      m_budget.release(it->second);
      m_query_bytes.erase(it);
    }
    m_queries.erase(slot);
  }

  bool m_onchip_small = false;

  template<bool FAST, int ONCHIP>
  static void run_one(const dp_problem& p, const score_tables& T, dp_workspace& w, dp_result& res) {
    std::vector<int64_t>  sv(9 * (ONCHIP > 0 ? ONCHIP : 1));
    std::vector<uint16_t> sm(3 * (ONCHIP > 0 ? ONCHIP : 1));
    w.sm_vals = sv.data();
    w.sm_meta = sm.data();
    group_t g;
    dp_run_v<FAST, ONCHIP>(g, p, T, w, res);
  }

  void run_dp(std::vector<dp_job*>& jobs, const options& opts, std::vector<launch_info>* log) override {
    maybe_fail("dp", m_calls_dp);
    std::vector<char> ws;
    size_t i0 = 0;
    while(i0 < jobs.size()) {
      // Launches cut like the CUDA engine
      size_t i1 = i0;
      double rect_sum = 0;
      const double rect_budget = m_plan.active() ? m_plan.budget() : 0;
      while(i1 < jobs.size()) {
        const double r = dp_planner::rect(jobs[i1]->prob);
        if(i1 > i0 && rect_budget > 0 && rect_sum + r > rect_budget) break;
        rect_sum += r;
        ++i1;
      }
      ++launches;
      const auto t0 = std::chrono::steady_clock::now();
      double cells = 0, max_ns = 0;
      for(size_t i = i0; i < i1; ++i) {
        dp_job* j = jobs[i];
        std::pair<const char*, const char*> q;
        {
          std::lock_guard<std::mutex> lk(m_mtx);
          q = m_queries.at(j->query);
        }
        dp_problem p = j->prob;
        p.A0 = m_ref->data() + j->a_off;
        p.B0 = j->dir ? q.second : q.first;
        const dp_ws_dims d = dp_workspace_dims(p, opts.dp_tb_cells);
        ws.resize(d.bytes());
        dp_workspace w = dp_carve(ws.data(), d);
        dp_result_clear(j->res);
        const auto tj = std::chrono::steady_clock::now();
        switch(opts.dp_kernel) {
        case DPK_V0: run_one<false, 0>(p, m_tables, w, j->res); break;
        case DPK_V1: run_one<true, 0>(p, m_tables, w, j->res); break;
        default:
          if(m_onchip_small) run_one<true, 8>(p, m_tables, w, j->res);
          else               run_one<true, DP_ONCHIP_NODES>(p, m_tables, w, j->res);
        }
        j->res.cycles = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - tj).count();
        if(j->res.cycles > max_ns) max_ns = (double)j->res.cycles;
        cells += (double)j->res.cells;
        if(j->res.status == DP_OK && !(p.m_o & dp::SEARCH_BIT))
          j->delta.assign(w.delta, w.delta + j->res.ndelta);
      }
      const auto t1 = std::chrono::steady_clock::now();
      m_plan.update(rect_sum, cells, std::chrono::duration<double>(t1 - t0).count());
      if(log) {
        launch_info li;
        li.n = (int)(i1 - i0);
        li.t_start  = std::chrono::duration<double>(t0.time_since_epoch()).count();
        li.t_end    = std::chrono::duration<double>(t1.time_since_epoch()).count();
        li.kernel_s = li.t_end - li.t_start;
        li.rect = rect_sum; li.cells = cells;
        for(size_t i = i0; i < i1; ++i) if(jobs[i]->res.status == DP_OK) li.delta_values += jobs[i]->res.ndelta;
        li.max_block_s = max_ns / 1e9;
        log->push_back(li);
      }
      i0 = i1;
    }
  }
};
} // namespace

std::unique_ptr<engine> make_host_engine(int id) {
  return std::unique_ptr<engine>(new host_engine(id));
}

} // namespace gpu
} // namespace mummer

// Check of the alignment kernel of the GPU back end without a GPU.
//
// Runs the portable DP code (include/mummer/gpu/sw_align_gpu_impl.hpp) with groups of real threads that have the
// barrier and warp shuffle semantics of a CUDA thread block (MGPU_HOST_SIMT, see gpu_compat.hpp), and compares every
// result with the CPU aligner of nucmer (src/tigr/sw_align.cc): end coordinates, return value and delta encoding.
// Covers the kernel variants v0 (gpu21), v1 (fewer barriers, register reuse) and v2 (on-chip rolling
// anti-diagonals, here with small capacities so that the moves between on-chip and device memory happen often),
// groups of 32, 64 and 128 threads, and also checks that the uniform state ends identical in every thread.
//
// The threads of a block are cooperative fibers on one host thread (fast), run in a new random order after every
// barrier and paused at random points inside the parallel loops, so that a missing barrier shows up as a wrong
// result whichever thread writes first; every tenth problem also runs with real host threads (true concurrency).
//
//   build: g++ -std=c++20 -O2 -pthread -DMGPU_HOST_SIMT -Iinclude gpu_tests/dp_simt_test.cc src/tigr/sw_align.cc \
//            src/tigr/tigrinc.cc        (x86-64: the fibers switch stacks with a few lines of assembly)
//   usage: dp_simt_test [PROBLEMS] [SEED]      exit status 0: all identical

#include <mummer/gpu/sw_align_gpu_impl.hpp>
#include <mummer/sw_align.hh>

#include <algorithm>
#include <barrier>
#include <atomic>
#include <chrono>
#include <functional>
#include <memory>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <thread>
#include <vector>

using namespace mummer::gpu;
namespace sw_align = mummer::sw_align;

static void fill_tables(score_tables& T) {
  for(int m = 0; m < 4; ++m) {
    for(int i = 0; i < 26; ++i)
      for(int j = 0; j < 26; ++j)
        T.match[m][i][j] = sw_align::MATCH_SCORE[m][i][j];
    T.open_gap[m] = sw_align::OPEN_GAP_SCORE[m];
    T.cont_gap[m] = sw_align::CONT_GAP_SCORE[m];
    T.good[m]     = sw_align::GOOD_SCORE[m];
  }
}

// Same layout as dp_workspace_dims / dp_carve (src/gpu/gpu_engine.hpp)
struct workspace {
  std::vector<char> mem;
  dp_workspace      w;
  workspace(const dp_problem& p, int64_t tb_limit) {
    int64_t N, M;
    dp_dims(p, N, M);
    if(N < 1) N = 1;
    if(M < 1) M = 1;
    const int64_t L = std::min(N, M);
    const int64_t dl_cap = L + 2, diag_cap = N + M + 2;
    int64_t tb_cap = 0;
    if(!(p.m_o & dp::SEARCH_BIT)) {
      const double full = (double)(L + 1) * (double)(N + M + 1) + 1;
      tb_cap = full < (double)tb_limit ? (int64_t)full : tb_limit;
    }
    const size_t bytes = sizeof(int64_t) * 9 * dl_cap + sizeof(uint16_t) * 3 * dl_cap + sizeof(uint16_t) * tb_cap +
      sizeof(int64_t) * (2 * diag_cap + 1) + (diag_cap + 2) + sizeof(int64_t) * (diag_cap + 2) + 64;
    mem.assign(bytes, 0x5a); // garbage, like device memory
    char* q = (char*)(((uintptr_t)mem.data() + 7) & ~(uintptr_t)7);
    w.vals = (int64_t*)q;     q += sizeof(int64_t) * 9 * dl_cap;
    w.diag_off = (int64_t*)q; q += sizeof(int64_t) * (diag_cap + 1);
    w.diag_lb  = (int64_t*)q; q += sizeof(int64_t) * diag_cap;
    w.delta    = (int64_t*)q; q += sizeof(int64_t) * (diag_cap + 2);
    w.meta     = (uint16_t*)q; q += sizeof(uint16_t) * 3 * dl_cap;
    w.tb       = (uint16_t*)q; q += sizeof(uint16_t) * tb_cap;
    w.path     = q;
    w.dl_cap = dl_cap; w.tb_cap = tb_cap; w.diag_cap = diag_cap;
    w.sm_vals = nullptr; w.sm_meta = nullptr;
  }
};

struct outcome {
  dp_result            r;
  std::vector<int64_t> delta;
  std::string          why; // non empty: inconsistent threads
};

//
// Cooperative fibers (x86-64 System V): mgpu_ctx_switch saves the callee saved registers of the running fiber on its
// stack, stores its stack pointer, and resumes the fiber whose stack pointer it is given.
//
extern "C" void mgpu_ctx_switch(void** save_sp, void* load_sp);
asm(".text\n"
    ".globl mgpu_ctx_switch\n"
    ".type mgpu_ctx_switch,@function\n"
    "mgpu_ctx_switch:\n"
    "  pushq %rbp\n  pushq %rbx\n  pushq %r12\n  pushq %r13\n  pushq %r14\n  pushq %r15\n"
    "  movq %rsp, (%rdi)\n"
    "  movq %rsi, %rsp\n"
    "  popq %r15\n  popq %r14\n  popq %r13\n  popq %r12\n  popq %rbx\n  popq %rbp\n"
    "  ret\n"
    ".size mgpu_ctx_switch, .-mgpu_ctx_switch\n");

struct fiber_block {
  int                            G = 0;
  std::vector<void*>             sp;
  void*                          sched_sp = nullptr;
  std::vector<std::vector<char>> stacks;
  std::vector<char>              done;     // 1 finished, 2 abandoned (deadlock)
  std::vector<char>              waiting;  // waiting at a barrier
  int                            cur = 0;
  int                            arrived = 0;      // block barrier
  uint64_t                       gen = 0;
  std::vector<int>               warrived;         // warp barriers
  std::vector<uint64_t>          wgen;
  uint64_t                       progress = 0;     // barriers completed + fibers finished
  bool                           deadlock = false;
  std::function<void(int)>       body;
  std::mt19937_64                rng{ 12345 };
};
static fiber_block* g_fb = nullptr;

[[noreturn]] static void fiber_entry() {
  fiber_block* fb = g_fb;
  const int    r  = fb->cur;
  fb->body(r);
  fb->done[r] = 1;
  mgpu_ctx_switch(&fb->sp[r], fb->sched_sp);
  __builtin_unreachable();
}
static void fiber_yield(fiber_block* fb) { mgpu_ctx_switch(&fb->sp[fb->cur], fb->sched_sp); }
// The threads of the block can never meet again (a thread finished or waits at another barrier: control flow that
// differs between threads, a bug): the fiber is abandoned, its stack is reused by the next run
[[noreturn]] static void fiber_abandon(fiber_block* fb) {
  fb->done[fb->cur] = 2;
  mgpu_ctx_switch(&fb->sp[fb->cur], fb->sched_sp);
  __builtin_unreachable();
}
static void fiber_sync(simt_block* b) {
  fiber_block* fb = (fiber_block*)b->ctx;
  const uint64_t g = fb->gen;
  if(++fb->arrived == fb->G) { fb->arrived = 0; ++fb->gen; ++fb->progress; return; }
  fb->waiting[fb->cur] = 1;
  while(fb->gen == g && !fb->deadlock) fiber_yield(fb);
  fb->waiting[fb->cur] = 0;
  if(fb->deadlock) fiber_abandon(fb);
}
static void fiber_wsync(simt_block* b, int w) {
  fiber_block* fb = (fiber_block*)b->ctx;
  const int lanes = std::min(32, fb->G - 32 * w);
  const uint64_t g = fb->wgen[w];
  if(++fb->warrived[w] == lanes) { fb->warrived[w] = 0; ++fb->wgen[w]; ++fb->progress; return; }
  fb->waiting[fb->cur] = 1;
  while(fb->wgen[w] == g && !fb->deadlock) fiber_yield(fb);
  fb->waiting[fb->cur] = 0;
  if(fb->deadlock) fiber_abandon(fb);
}
static void fiber_pause(simt_block* b) { fiber_yield((fiber_block*)b->ctx); }

// Returns false on a deadlock
static bool run_fibers(fiber_block& fb, int G, std::function<void(int)> body) {
  fb.G = G; fb.body = std::move(body); fb.arrived = 0; fb.gen = 0; fb.progress = 0; fb.deadlock = false;
  fb.sp.assign(G, nullptr);
  fb.done.assign(G, 0);
  fb.waiting.assign(G, 0);
  fb.warrived.assign((G + 31) / 32, 0);
  fb.wgen.assign((G + 31) / 32, 0);
  if((int)fb.stacks.size() < G) fb.stacks.resize(G);
  for(int r = 0; r < G; ++r) {
    auto& st = fb.stacks[r];
    if(st.empty()) st.resize(256 << 10);
    void** s = (void**)(((uintptr_t)(st.data() + st.size())) & ~(uintptr_t)15);
    *--s = nullptr;                  // return address of fiber_entry (never used)
    *--s = (void*)&fiber_entry;      // where mgpu_ctx_switch returns to
    for(int k = 0; k < 6; ++k) *--s = nullptr;
    fb.sp[r] = s;
  }
  g_fb = &fb;
  std::vector<int> order(G);
  for(int r = 0; r < G; ++r) order[r] = r;
  int  left = G;
  bool dead = false;
  std::vector<uint64_t> frozen_until(G, 0);
  uint64_t round = 0;
  while(left > 0) {
    ++round;
    const uint64_t p0 = fb.progress;
    std::shuffle(order.begin(), order.end(), fb.rng);
    // Some rounds run only some fibers, and now and then a fiber is frozen for many rounds: the other threads get
    // ahead of it by several barriers of their warp, as a warp can on the hardware
    const bool full = fb.rng() % 2 == 0;
    if(fb.rng() % 4 == 0) {
      const int r = (int)(fb.rng() % G);
      if(!fb.done[r]) frozen_until[r] = round + 1 + fb.rng() % 40;
    }
    bool any_frozen = false;
    for(int r : order) {
      if(fb.done[r]) continue;
      if(frozen_until[r] > round) { any_frozen = true; continue; }
      if(!full && fb.rng() % 5 < 3) continue;
      fb.cur = r;
      mgpu_ctx_switch(&fb.sched_sp, fb.sp[r]);
      if(fb.done[r]) { --left; ++fb.progress; }
    }
    if(full && !any_frozen && !fb.deadlock && fb.progress == p0 && left > 0) {
      bool all_wait = true;
      for(int r = 0; r < G; ++r) if(!fb.done[r] && !fb.waiting[r]) all_wait = false;
      if(all_wait) { fb.deadlock = true; dead = true; }
    }
  }
  return !dead;
}

static void thread_sync(simt_block* b) { ((std::vector<std::barrier<>*>*)b->ctx)->at(0)->arrive_and_wait(); }
static void thread_wsync(simt_block* b, int w) { ((std::vector<std::barrier<>*>*)b->ctx)->at(1 + w)->arrive_and_wait(); }
static void thread_pause(simt_block*) { std::this_thread::yield(); }

template<bool FAST, int ONCHIP>
static outcome run_simt(int G, const dp_problem& p, const score_tables& T, int64_t tb_limit, int jitter, bool threads) {
  static fiber_block fb;
  workspace ws(p, tb_limit);
  std::vector<int64_t>  sm_vals(9 * std::max(ONCHIP, 1), 0x5a5a);
  std::vector<uint16_t> sm_meta(3 * std::max(ONCHIP, 1), 0x5a5a);
  ws.w.sm_vals = sm_vals.data();
  ws.w.sm_meta = sm_meta.data();
  std::vector<std::unique_ptr<std::barrier<>>> bars;
  std::vector<std::barrier<>*>                 barp;
  bars.emplace_back(new std::barrier<>(G));
  for(int w = 0; w < (G + 31) / 32; ++w) bars.emplace_back(new std::barrier<>(std::min(32, G - 32 * w)));
  for(auto& b : bars) barp.push_back(b.get());
  std::vector<int64_t>  xa(G), xb(G);
  std::vector<int64_t>  smem64(MGPU_SMEM64, 0x5a);
  std::vector<int>      smem32(64, 0x5a);
  simt_block            blk;
  blk.xa = xa.data(); blk.xb = xb.data(); blk.jitter = jitter;
  if(threads) { blk.sync = thread_sync; blk.wsync = thread_wsync; blk.pause = thread_pause; blk.ctx = &barp; }
  else        { blk.sync = fiber_sync;  blk.wsync = fiber_wsync;  blk.pause = fiber_pause;  blk.ctx = &fb; }
  std::vector<dp_result> res(G);
  auto body = [&](int r) {
    group_t g;
    g.rank = r; g.size = G; g.smem64 = smem64.data(); g.smem32 = smem32.data(); g.simt = &blk;
    dp_result rr;
    dp_result_clear(rr);
    dp_workspace w = ws.w;
    dp_run_v<FAST, ONCHIP>(g, p, T, w, rr);
    res[r] = rr;
  };
  outcome o;
  if(threads) {
    // A deadlock of real threads cannot be undone: a watchdog ends the test
    std::atomic<bool> finished{false};
    std::thread watchdog([&]() {
        for(int t = 0; t < 1200 && !finished; ++t) std::this_thread::sleep_for(std::chrono::milliseconds(100));
        if(!finished) { printf("FAIL: deadlock of the host threads (control flow differs between threads)\n"); fflush(stdout); std::_Exit(2); }
      });
    std::vector<std::thread> th;
    for(int r = 0; r < G; ++r) th.emplace_back(body, r);
    for(auto& t : th) t.join();
    finished = true;
    watchdog.join();
  } else if(!run_fibers(fb, G, body)) {
    o.why = "deadlock: the threads do not meet at the same barriers (control flow differs between threads)";
    o.r = res[0];
    return o;
  }
  o.r = res[0];
  for(int r = 1; r < G && o.why.empty(); ++r) {
    const dp_result& a = res[0];
    const dp_result& b = res[r];
    if(a.status != b.status || a.target_reached != b.target_reached || a.Aend != b.Aend || a.Bend != b.Bend ||
       a.ndelta != b.ndelta || a.cells != b.cells || a.diags != b.diags || a.max_width != b.max_width ||
       a.switches != b.switches)
      o.why = "thread " + std::to_string(r) + " ends with another uniform state than thread 0";
  }
  if(o.r.status == DP_OK && !(p.m_o & dp::SEARCH_BIT))
    o.delta.assign(ws.w.delta, ws.w.delta + o.r.ndelta);
  return o;
}

// Sequence generator: random, low complexity (ties), or tandem repeats
static std::string random_seq(std::mt19937_64& rng, size_t n, int kind) {
  static const char* nt = "acgt";
  std::string s(n, 'a');
  if(kind == 0) {
    for(auto& c : s) c = nt[rng() % 4];
  } else if(kind == 1) {        // homopolymer runs: many equal scores
    size_t i = 0;
    while(i < n) {
      const char c = nt[rng() % 2];
      const size_t run = 1 + rng() % 40;
      for(size_t k = 0; k < run && i < n; ++k) s[i++] = c;
    }
  } else {                      // tandem repeat of a short motif
    std::string motif;
    const size_t ml = 2 + rng() % 7;
    for(size_t k = 0; k < ml; ++k) motif.push_back(nt[rng() % 4]);
    for(size_t i = 0; i < n; ++i) s[i] = motif[i % ml];
  }
  return s;
}

static std::string mutate(std::mt19937_64& rng, const std::string& a, double sub, double indel, bool long_indel) {
  static const char* nt = "acgt";
  std::string b;
  b.reserve(a.size() + 64);
  std::uniform_real_distribution<double> U(0, 1);
  for(size_t i = 0; i < a.size(); ++i) {
    const double u = U(rng);
    if(u < indel / 2) {                // deletion
      continue;
    } else if(u < indel) {             // insertion
      b.push_back(nt[rng() % 4]);
      b.push_back(a[i]);
    } else if(u < indel + sub) {
      b.push_back(nt[rng() % 4]);
    } else {
      b.push_back(a[i]);
    }
    if(long_indel && U(rng) < 0.004) {
      const int len = 20 + (int)(rng() % 60);
      if(rng() % 2) i += len;          // long deletion
      else for(int k = 0; k < len; ++k) b.push_back(nt[rng() % 4]);
    }
  }
  return b;
}

struct problem {
  std::string A, B;   // 1 based with sentinels
  dp_problem  p;
  std::string desc;
};

int main(int argc, char* argv[]) {
  const int      nprob = argc > 1 ? atoi(argv[1]) : 120;
  const uint64_t seed  = argc > 2 ? strtoull(argv[2], nullptr, 10) : 1;
  std::mt19937_64 rng(seed);
  score_tables T;
  fill_tables(T);
  const int64_t tb_limit = (int64_t)1 << 22;

  static const unsigned modes[] = { sw_align::FORWARD_ALIGN, sw_align::OPTIMAL_FORWARD_ALIGN,
                                    sw_align::FORCED_FORWARD_ALIGN, sw_align::OPTIMAL_FORWARD_ALIGN | sw_align::SEQEND_BIT,
                                    sw_align::FORWARD_SEARCH, sw_align::OPTIMAL_FORWARD_SEARCH,
                                    sw_align::FORCED_FORWARD_SEARCH, sw_align::BACKWARD_SEARCH,
                                    sw_align::OPTIMAL_BACKWARD_SEARCH, sw_align::FORCED_BACKWARD_SEARCH,
                                    sw_align::OPTIMAL_BACKWARD_SEARCH | sw_align::SEQEND_BIT };
  // Sizes around the thresholds of the kernels: one warp (32), the small problem kernel (dl_cap 66), 128 threads
  static const int sizes[] = { 1, 2, 3, 31, 32, 33, 62, 63, 64, 65, 66, 67, 127, 128, 129, 130, 160, 200, 260, 400 };

  std::vector<problem> probs;
  for(int k = 0; k < nprob; ++k) {
    problem pr;
    const int kind = k % 7 == 3 ? 1 : (k % 11 == 5 ? 2 : 0);
    const double subs[] = { 0.0, 0.01, 0.05, 0.12, 0.25, 0.5 };
    const double sub    = subs[rng() % 6];
    const double indel  = (rng() % 3 == 0) ? 0.0 : sub / 3;
    const bool   longid = rng() % 4 == 0;
    const std::string base = random_seq(rng, 1400, kind);
    std::string a = base, b = mutate(rng, base, sub, indel, longid);
    if(b.size() < 900) b += random_seq(rng, 900 - b.size(), 0);
    pr.A = std::string(1, '\0') + a + std::string(1, '\0');
    pr.B = std::string(1, '\0') + b + std::string(1, '\0');
    unsigned m_o = modes[rng() % (sizeof(modes) / sizeof(modes[0]))];
    int64_t n = sizes[rng() % (sizeof(sizes) / sizeof(sizes[0]))];
    int64_t m = (rng() % 3 == 0) ? n : sizes[rng() % (sizeof(sizes) / sizeof(sizes[0]))];
    if(rng() % 5 == 0) { n += rng() % 300; m += rng() % 300; }
    if(k % 6 == 2) {
      // Identical sequences, long: anti-diagonals wider than 128 nodes (X-drop keeps nodes ~70 off the diagonal)
      b = a;
      pr.B = std::string(1, '\0') + b + std::string(1, '\0');
      static const unsigned wide_modes[] = { sw_align::FORWARD_ALIGN, sw_align::OPTIMAL_FORWARD_ALIGN,
                                             sw_align::FORCED_FORWARD_ALIGN };
      m_o = wide_modes[rng() % 3];
      n = 450 + rng() % 250;
      m = n + (int64_t)(rng() % 9) - 4;
    }
    dp_problem& p = pr.p;
    p.m_o = m_o;
    p.break_len   = (rng() % 4 == 0) ? 20 + (int)(rng() % 60) : 200;
    // With the default break length (200) the X-drop band is at most ~80 nodes wide; nucmer -b 600 / 1000 widens
    // it beyond the 128 threads of a block
    if(k % 6 == 2) p.break_len = (k % 12 == 2) ? 600 : 1000;
    p.banding     = (rng() % 6 == 0) ? 5 + (int)(rng() % 80) : 0;
    p.matrix_type = sw_align::NUCLEOTIDE;
    const int64_t la = (int64_t)a.size(), lb = (int64_t)b.size();
    if(m_o & dp::DIRECTION_BIT) {
      const int64_t s = 1 + rng() % 200;
      p.Astart = s; p.Aend = std::min<int64_t>(la, s + n - 1);
      const int64_t t = std::max<int64_t>(1, std::min<int64_t>(lb - 1, s + (int64_t)(rng() % 7) - 3));
      p.Bstart = t; p.Bend = std::min<int64_t>(lb, t + m - 1);
    } else {
      const int64_t s = std::min<int64_t>(la, 600 + rng() % 400);
      p.Astart = s; p.Aend = std::max<int64_t>(1, s - n + 1);
      const int64_t t = std::max<int64_t>(1, std::min<int64_t>(lb, s + (int64_t)(rng() % 7) - 3));
      p.Bstart = t; p.Bend = std::max<int64_t>(1, t - m + 1);
    }
    p.A0 = pr.A.c_str();
    p.B0 = pr.B.c_str();
    char d[200];
    snprintf(d, sizeof(d), "m_o=0x%x A=%ld..%ld B=%ld..%ld break=%d band=%d kind=%d sub=%.2f%s", m_o,
             (long)p.Astart, (long)p.Aend, (long)p.Bstart, (long)p.Bend, p.break_len, p.banding, kind, sub,
             k % 6 == 2 ? " identical" : "");
    pr.desc = d;
    probs.push_back(std::move(pr));
  }

  struct config { const char* name; int G; outcome (*run)(int, const dp_problem&, const score_tables&, int64_t, int, bool); };
  const config configs[] = {
    { "v0 x32",          32,  run_simt<false, 0> },
    { "v1 x32",          32,  run_simt<true, 0> },
    { "v1 x64",          64,  run_simt<true, 0> },
    { "v1 x128",         128, run_simt<true, 0> },
    { "v2(onchip 8) x32",  32, run_simt<true, 8> },
    { "v2(onchip 40) x64", 64, run_simt<true, 40> },
    { "v2(onchip 96) x32", 32, run_simt<true, 96> },
    { "v2(onchip 128) x128", 128, run_simt<true, 128> },
    { "v0 x64",          64,  run_simt<false, 0> },
  };

  int     fail = 0;
  int64_t checked = 0, switches = 0, onchip_diags = 0, w32 = 0, w128 = 0, wide = 0;
  for(size_t k = 0; k < probs.size(); ++k) {
    const problem& pr = probs[k];
    const dp_problem& p = pr.p;
    // CPU reference
    sw_align::aligner        cpu(p.break_len, p.banding, p.matrix_type);
    sw_align::DiagonalMatrix Diag;
    long cAend = p.Aend, cBend = p.Bend;
    std::vector<long> cD;
    const bool crv = cpu.alignEngineCPU(p.A0, p.Astart, cAend, p.B0, p.Bstart, cBend, cD, p.m_o, Diag);
    for(const auto& c : configs) {
     for(int mode = 0; mode < 2; ++mode) {
      // mode 0: fibers (all problems); mode 1: host threads, every tenth problem, groups of 32 and 64
      const bool threads = mode == 1;
      if(threads && (k % 10 != 0 || c.G > 64)) continue;
      const int jitter = threads ? (k % 20 == 0 ? 0 : 5) : (k % 3 == 0 ? 0 : 3 + (int)(k % 5));
      const outcome o = c.run(c.G, p, T, tb_limit, jitter, threads);
      ++checked;
      switches += o.r.switches;
      onchip_diags += o.r.diags_onchip;
      bool ok = o.why.empty() && o.r.status == DP_OK && (bool)o.r.target_reached == crv && o.r.Aend == cAend &&
        o.r.Bend == cBend;
      if(ok && !(p.m_o & dp::SEARCH_BIT))
        ok = o.delta.size() == cD.size() && std::equal(cD.begin(), cD.end(), o.delta.begin());
      if(!ok) {
        if(++fail <= 10)
          printf("FAIL %-20s%s problem %zu (%s): cpu=(%d,%ld,%ld,%zu deltas) simt=(status %d, %d,%ld,%ld,%zu deltas) %s\n",
                 c.name, threads ? " (threads)" : "", k, pr.desc.c_str(), crv, cAend, cBend, cD.size(), o.r.status, o.r.target_reached,
                 (long)o.r.Aend, (long)o.r.Bend, o.delta.size(), o.why.c_str());
      }
      if(!threads && c.G == 32 && c.run == run_simt<true, 0>) {
        w32 += o.r.diags_w32; w128 += o.r.diags_w128; wide += o.r.diags - o.r.diags_w32 - o.r.diags_w128;
      }
     }
    }
  }
  printf("%s: %ld kernel runs on %zu problems (%zu modes, sizes 1-700), %d failures; anti-diagonals of width "
         "<=32: %ld, 33-128: %ld, >128: %ld; v2 on-chip anti-diagonals %ld, storage moves %ld\n",
         fail ? "FAIL" : "ok", (long)checked, probs.size(), sizeof(modes) / sizeof(modes[0]), fail, (long)w32,
         (long)w128, (long)wide, (long)onchip_diags, (long)switches);
  return fail ? 1 : 0;
}

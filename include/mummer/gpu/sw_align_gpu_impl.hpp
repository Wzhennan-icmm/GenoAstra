// Portable (host + CUDA device) port of sw_align::aligner::_alignEngine
// and generateDelta (src/tigr/sw_align.cc).
//
// The edit matrix is computed one anti-diagonal at a time. All the nodes
// of an anti-diagonal are independent, so a group of threads (a CUDA
// block) computes them in parallel. The sequential parts of the original
// algorithm (running global maximum with ">=" tie breaking, trimming of
// hopeless nodes on both ends, banding) are reproduced exactly with group
// reductions, so the result (end coordinates, return value and delta
// encoding) is bit for bit identical to the CPU implementation.

#ifndef __MUMMER_SW_ALIGN_GPU_IMPL_HPP__
#define __MUMMER_SW_ALIGN_GPU_IMPL_HPP__

#include <cmath>
#include "gpu_compat.hpp"

namespace mummer {
namespace gpu {

namespace dp {
// Must match sw_align.cc
static const int DELETE = 0;
static const int INSERT = 1;
static const int MATCH  = 2;
static const int START  = 3;
static const int NONE   = 4;

// Must match sw_align.hh
static const unsigned int DIRECTION_BIT = 0x1;
static const unsigned int SEARCH_BIT    = 0x2;
static const unsigned int FORCED_BIT    = 0x4;
static const unsigned int OPTIMAL_BIT   = 0x8;
static const unsigned int SEQEND_BIT    = 0x10;

static const char STOP_CHAR = 'O';
} // namespace dp

struct score_tables {
  int match[4][26][26];
  int open_gap[4];
  int cont_gap[4];
  int good[4];
};

struct dp_problem {
  const char* A0;
  const char* B0;
  int64_t     Astart, Aend, Bstart, Bend;
  uint32_t    m_o;
  int32_t     break_len, banding, matrix_type;
};

enum dp_status : int32_t { DP_OK = 0, DP_TB_OVERFLOW = 1, DP_DIAG_OVERFLOW = 2, DP_BAD_PATH = 3, DP_NOT_RUN = 4 };

struct dp_result {
  int32_t status;
  int32_t target_reached;
  int64_t Aend, Bend;
  int64_t ndelta;
  int64_t cells;        // number of nodes computed (statistics)
  // Statistics of the work, for --gpu-stats / --profile
  int64_t diags;        // anti-diagonals computed
  int64_t max_width;    // nodes of the widest anti-diagonal
  int64_t diags_w32;    // anti-diagonals of at most 32 nodes
  int64_t diags_w128;   // anti-diagonals of 33 to 128 nodes
  int64_t diags_onchip; // anti-diagonals computed in on-chip memory (kernel v2)
  int64_t cycles;       // CUDA: clock cycles of the thread block; host engine: nanoseconds
  int32_t switches;     // kernel v2: moves of the rolling anti-diagonals between on-chip and device memory
  int32_t reserved;
};

MGPU_HD MGPU_INLINE void dp_result_clear(dp_result& r) {
  r.status = 4; r.target_reached = 0; r.Aend = 0; r.Bend = 0; r.ndelta = 0; r.cells = 0;
  r.diags = 0; r.max_width = 0; r.diags_w32 = 0; r.diags_w128 = 0; r.diags_onchip = 0; r.cycles = 0;
  r.switches = 0; r.reserved = 0;
}

// Per problem work memory. All arrays in the same memory space as the
// sequences (host or device).
struct dp_workspace {
  int64_t*  vals;     // [3 slots][3 edits][dl_cap]
  uint16_t* meta;     // [3 slots][dl_cap]
  int64_t   dl_cap;   // max anti-diagonal length
  uint16_t* tb;       // traceback node meta for all diagonals
  int64_t   tb_cap;
  int64_t*  diag_off; // [diag_cap + 1] offset of each diagonal in tb
  int64_t*  diag_lb;  // [diag_cap] lbound of each diagonal
  int64_t   diag_cap;
  char*     path;     // [diag_cap + 2]
  int64_t*  delta;    // [diag_cap + 2]
  // Kernel v2: on-chip copies of the three rolling anti-diagonals, ONCHIP nodes each
  int64_t*  sm_vals;  // [3 slots][3 edits][ONCHIP]
  uint16_t* sm_meta;  // [3 slots][ONCHIP]
};

// Packed node meta: used[DELETE] bits 0-2, used[INSERT] 3-5, used[MATCH] 6-8, m_max 9-10
MGPU_HD MGPU_INLINE uint16_t pack_meta(int ud, int ui, int um, int mx) {
  return (uint16_t)(ud | (ui << 3) | (um << 6) | (mx << 9));
}
MGPU_HD MGPU_INLINE int meta_used(uint16_t m, int e) { return (m >> (3 * e)) & 7; }
MGPU_HD MGPU_INLINE int meta_max(uint16_t m) { return (m >> 9) & 3; }

// scoreEdit(): returns the selected edit, sets val
MGPU_HD MGPU_INLINE int score_edit(int64_t del, int64_t ins, int64_t mat, int64_t& val) {
  if(del > ins) {
    if(del > mat) { val = del; return dp::DELETE; }
    val = mat; return dp::MATCH;
  } else if(ins > mat) {
    val = ins; return dp::INSERT;
  }
  val = mat; return dp::MATCH;
}

MGPU_HD MGPU_INLINE int max_score(int64_t vd, int64_t vi, int64_t vm) {
  if(vd > vi) return vd > vm ? dp::DELETE : dp::MATCH;
  return vi > vm ? dp::INSERT : dp::MATCH;
}

MGPU_HD MGPU_INLINE char dp_toupper_alpha(char c) {
  // isalpha() in the C locale + toupper()
  if(c >= 'a' && c <= 'z') return (char)(c - 'a' + 'A');
  if(c >= 'A' && c <= 'Z') return c;
  return dp::STOP_CHAR;
}

// Size of the work memory needed (number of nodes / diagonals) by a problem.
MGPU_HD MGPU_INLINE void dp_dims(const dp_problem& p, int64_t& N, int64_t& M) {
  if(p.m_o & dp::DIRECTION_BIT) {
    N = p.Aend - p.Astart + 1;
    M = p.Bend - p.Bstart + 1;
  } else {
    N = p.Astart - p.Aend + 1;
    M = p.Bstart - p.Bend + 1;
  }
}

// Kernel variants of the alignment (identical results, see gpu_tests/dp_simt_test.cc):
//  v0  FAST=false ONCHIP=0: the gpu21 kernel.
//  v1  FAST=true  ONCHIP=0: fewer barriers per anti-diagonal. When the anti-diagonal is not wider than the group,
//      each thread computes one node and the trimming uses the score kept in a register instead of reading the node
//      back; the reductions of a one warp group use the shuffle result directly, those of larger groups need one
//      barrier instead of three; the traceback bookkeeping of thread 0 needs no barrier (only thread 0 reads it).
//  v2  FAST=true  ONCHIP>0: v1, and the three rolling anti-diagonals live in on-chip memory (w.sm_vals, w.sm_meta)
//      while they fit in ONCHIP nodes. When the anti-diagonal to compute does not fit, the two previous ones are
//      moved to device memory at that diagonal boundary, and back when the width falls below 3/4 of the capacity.
template<bool FAST, int ONCHIP>
MGPU_HD MGPU_INLINE void dp_run_v(const group_t& g, const dp_problem& p, const score_tables& T,
                                  dp_workspace& w, dp_result& res) {
  const int64_t min_score = INT64_MIN;
  const unsigned int m_o  = p.m_o;
  const int mt            = p.matrix_type;
  const int CONT          = T.cont_gap[mt];
  const int OPEN          = T.open_gap[mt];
  const int64_t max_diff  = (int64_t)T.good[mt] * p.break_len;
  const int64_t break_len = p.break_len;

  int64_t high_score = min_score, xhigh_score = min_score;
  int64_t Dl = 2, lbound = 0, rbound = 0;
  int64_t FinishCt = 0, FinishCDi = 0, xFinishCt = 0, xFinishCDi = 0;
  int64_t N, M, L;
  double  Dmid = .5;
  const double Dband = p.banding / 2.0;
  int64_t cells = 0;
  int64_t maxw = 0, d32 = 0, d128 = 0, don = 0;
  int32_t nswitch = 0;
  const bool keep_tb = !(m_o & dp::SEARCH_BIT);

  const char *A, *B;
  if(m_o & dp::DIRECTION_BIT) {
    A = p.A0 + (p.Astart - 1);
    B = p.B0 + (p.Bstart - 1);
    N = p.Aend - p.Astart + 1;
    M = p.Bend - p.Bstart + 1;
  } else {
    A = p.A0 + (p.Astart + 1);
    B = p.B0 + (p.Bstart + 1);
    N = p.Astart - p.Aend + 1;
    M = p.Bstart - p.Bend + 1;
  }
  const int64_t Dir = (m_o & dp::DIRECTION_BIT) ? 1 : -1;

  res.status = DP_OK; res.ndelta = 0; res.target_reached = 0;
  L = N < M ? N : M;
  if(L + 2 > w.dl_cap || N + M + 1 > w.diag_cap) { res.status = DP_DIAG_OVERFLOW; return; }

  const int64_t dl_cap = w.dl_cap;
  // Storage of the three rolling anti-diagonals: device memory, or on-chip (v2)
  int64_t*  vbase   = w.vals;
  uint16_t* mbase   = w.meta;
  int64_t   vstride = dl_cap;
  bool      onchip  = false;
#define VAL(slot, e, i) vbase[((slot) * 3 + (e)) * vstride + (i)]
#define META(slot, i)   mbase[(slot) * vstride + (i)]

  // Per diagonal bounds of the last two diagonals (as created)
  int64_t prev_lb = 0, prev_rb = 0, pprev_lb = 0, pprev_rb = 0;

  //-- Diagonal 0: node (0, 0)
  group_single(g, [&]() {
      VAL(0, dp::DELETE, 0) = min_score;
      VAL(0, dp::INSERT, 0) = min_score;
      VAL(0, dp::MATCH, 0)  = 0;
      META(0, 0) = pack_meta(dp::NONE, dp::NONE, dp::START, dp::MATCH);
      if(keep_tb) {
        w.diag_off[0] = 0;
        w.diag_lb[0]  = 0;
        w.tb[0]       = pack_meta(dp::NONE, dp::NONE, dp::START, dp::MATCH);
        w.diag_off[1] = 1;
      }
    });
  prev_lb = lbound;
  prev_rb = rbound++;
  int64_t tb_off = 1;

  int64_t Dct;
  for(Dct = 1; Dct <= N + M && (Dct - FinishCt) <= break_len && lbound <= rbound; Dct++) {
    const int     cur  = (int)(Dct % 3);
    const int     prv  = (int)((Dct - 1) % 3);
    const int     pprv = (int)((Dct + 1) % 3); // == (Dct - 2) % 3
    const int64_t cur_lb = lbound, cur_rb = rbound;
    const int64_t Ds     = rbound - lbound + 1;
    cells += Ds;
    if(Ds > maxw) maxw = Ds;
    if(Ds <= 32) ++d32;
    else if(Ds <= 128) ++d128;

    if(keep_tb && tb_off + Ds > w.tb_cap) { res.status = DP_TB_OVERFLOW; return; }

    int Iadj, Dadj, Madj;
    if(Dct <= N) {
      Iadj = 0;
      Madj = -1;
    } else {
      Iadj = 1;
      Madj = Dct == N + 1 ? 0 : 1;
    }
    Dadj = Iadj - 1;

    const int64_t PDs  = prev_rb - prev_lb + 1;
    const int64_t PDi0 = lbound + Dadj - prev_lb;
    int64_t PPDs, PPDi0;
    if(Dct - 2 >= 0) {
      PPDs  = pprev_rb - pprev_lb + 1;
      PPDi0 = lbound + Madj - pprev_lb;
    } else {
      PPDi0 = PPDs = 0;
    }

    if(ONCHIP > 0) {
      const bool fits = onchip ? Ds <= ONCHIP : (Ds <= (ONCHIP * 3) / 4 && PDs <= ONCHIP && PPDs <= ONCHIP);
      if(fits != onchip) {
        // Move the two previous anti-diagonals, all that the computation reads
        int64_t*      nv = fits ? w.sm_vals : w.vals;
        uint16_t*     nm = fits ? w.sm_meta : w.meta;
        const int64_t ns = fits ? (int64_t)ONCHIP : dl_cap;
        group_for(g, 0, PDs + PPDs, [&](int64_t i) {
            const int     slot = i < PDs ? prv : pprv;
            const int64_t k    = i < PDs ? i : i - PDs;
            for(int e = 0; e < 3; ++e)
              nv[(slot * 3 + e) * ns + k] = vbase[(slot * 3 + e) * vstride + k];
            nm[slot * ns + k] = mbase[slot * vstride + k];
          });
        vbase = nv; mbase = nm; vstride = ns; onchip = fits;
        ++nswitch;
      }
      if(onchip) ++don;
    }

    if(m_o & dp::FORCED_BIT)
      high_score = min_score;

    // Compute all nodes of the diagonal. Track the local arg max (ties
    // broken toward largest CDi, like the sequential '>=' update).
    int64_t lmax = INT64_MIN, lidx = -1;
    bool    any  = false;
    int64_t my_nm = 0;   // v1: score of the node of this thread (one node per thread when Ds <= g.size)
    group_for(g, 0, Ds, [&](int64_t Di) {
        const int64_t CDi = lbound + Di;
        int64_t vd, vi, vm;
        int     ud, ui, um;
        const int64_t PDi = PDi0 + Di;
        if(PDi >= 0 && PDi < PDs) {
          const uint16_t pm = META(prv, PDi);
          ud = score_edit(wadd(VAL(prv, dp::DELETE, PDi), meta_used(pm, dp::DELETE) == dp::NONE ? 0 : CONT),
                          wadd(VAL(prv, dp::INSERT, PDi), meta_used(pm, dp::INSERT) == dp::NONE ? 0 : OPEN),
                          wadd(VAL(prv, dp::MATCH, PDi),  meta_used(pm, dp::MATCH)  == dp::NONE ? 0 : OPEN), vd);
        } else {
          vd = min_score; ud = dp::NONE;
        }
        const int64_t PDi1 = PDi + 1;
        if(PDi1 >= 0 && PDi1 < PDs) {
          const uint16_t pm = META(prv, PDi1);
          ui = score_edit(wadd(VAL(prv, dp::DELETE, PDi1), meta_used(pm, dp::DELETE) == dp::NONE ? 0 : OPEN),
                          wadd(VAL(prv, dp::INSERT, PDi1), meta_used(pm, dp::INSERT) == dp::NONE ? 0 : CONT),
                          wadd(VAL(prv, dp::MATCH, PDi1),  meta_used(pm, dp::MATCH)  == dp::NONE ? 0 : OPEN), vi);
        } else {
          vi = min_score; ui = dp::NONE;
        }
        const int64_t PPDi = PPDi0 + Di;
        if(PPDi >= 0 && PPDi < PPDs) {
          um = score_edit(VAL(pprv, dp::DELETE, PPDi), VAL(pprv, dp::INSERT, PPDi), VAL(pprv, dp::MATCH, PPDi), vm);
          char Ac, Bc;
          if(Dct <= N) {
            Ac = *(A + ((Dct - CDi) * Dir));
            Bc = *(B + ((CDi) * Dir));
          } else {
            Ac = *(A + ((N - CDi) * Dir));
            Bc = *(B + ((Dct - N + CDi) * Dir));
          }
          Ac = dp_toupper_alpha(Ac);
          Bc = dp_toupper_alpha(Bc);
          vm = wadd(vm, T.match[mt][Ac - 'A'][Bc - 'A']);
        } else {
          vm = min_score; um = dp::NONE;
        }
        const int mx = max_score(vd, vi, vm);
        VAL(cur, dp::DELETE, Di) = vd;
        VAL(cur, dp::INSERT, Di) = vi;
        VAL(cur, dp::MATCH, Di)  = vm;
        const uint16_t meta = pack_meta(ud, ui, um, mx);
        META(cur, Di) = meta;
        if(keep_tb) w.tb[tb_off + Di] = meta;
        const int64_t nm = mx == dp::DELETE ? vd : (mx == dp::INSERT ? vi : vm);
        if(FAST) my_nm = nm;
        if(!any || nm > lmax || (nm == lmax && CDi > lidx)) { lmax = nm; lidx = CDi; any = true; }
      });
    if(FAST) grp_argmax_last1(g, lmax, lidx);
    else     grp_argmax_last(g, lmax, lidx);

    //-- Reset high_score if new global max was found
    if(lmax >= high_score) {
      high_score = lmax;
      FinishCt   = Dct;
      FinishCDi  = lidx;
    }

    if(keep_tb) {
      if(FAST) {   // read by thread 0 only (traceback)
        if(g.rank == 0) {
          w.diag_lb[Dct]      = cur_lb;
          w.diag_off[Dct + 1] = tb_off + Ds;
        }
      } else {
        group_single(g, [&]() {
            w.diag_lb[Dct]      = cur_lb;
            w.diag_off[Dct + 1] = tb_off + Ds;
          });
      }
      tb_off += Ds;
    }

    //-- Calculate max non-optimal score
    if((m_o & dp::SEQEND_BIT) && Dct >= L) {
      if(L == N) {
        if(lbound == 0) {
          const int     mx = meta_max(META(cur, 0));
          const int64_t v0 = VAL(cur, mx, 0);
          if(v0 >= xhigh_score) {
            xhigh_score = v0;
            xFinishCt   = Dct;
            xFinishCDi  = 0;
          }
        }
      } else { // L == M
        if(rbound == M) {
          const int64_t i  = M - cur_lb;
          const int     mx = meta_max(META(cur, i));
          const int64_t v0 = VAL(cur, mx, i);
          if(v0 >= xhigh_score) {
            xhigh_score = v0;
            xFinishCt   = Dct;
            xFinishCDi  = M;
          }
        }
      }
    }

    //-- Trim hopeless diagonal nodes
    int64_t first_good = Ds, last_good = -1;
    if(FAST && Ds <= g.size) {
      if(g.rank < Ds && !(wsub(high_score, my_nm) > max_diff)) {
        first_good = g.rank;
        last_good  = g.rank;
      }
    } else {
      group_for(g, 0, Ds, [&](int64_t Di) {
          const int     mx = meta_max(META(cur, Di));
          const int64_t nm = VAL(cur, mx, Di);
          if(!(wsub(high_score, nm) > max_diff)) {
            if(Di < first_good) first_good = Di;
            if(Di > last_good) last_good = Di;
          }
        });
    }
    if(FAST) grp_minmax1(g, first_good, last_good);
    else     grp_minmax(g, first_good, last_good);
    lbound += first_good;
    rbound -= (Ds - 1 - last_good);

    //-- Grow new diagonal and reset boundaries
    if(Dct < N && Dct < M) {
      Dl ++; rbound ++; Dmid = (Dct+1)/2.0;
    } else if(Dct >= N && Dct >= M) {
      Dl --; lbound --; Dmid = N - (Dct+1)/2.0;
    } else if(Dct >= N) {
      lbound --; Dmid = N - (Dct+1)/2.0;
    } else {
      rbound ++; Dmid = (Dct+1)/2.0;
    }

    //-- Trim at hard band
    if(Dband > 0) {
      const int64_t tlb = (int64_t)ceil(Dmid - Dband);
      if(lbound < tlb)
        lbound = tlb;
      const int64_t trb = (int64_t)floor(Dmid + Dband);
      if(rbound > trb)
        rbound = trb;
    }

    if(lbound < 0)
      lbound = 0;
    if(rbound >= Dl)
      rbound = Dl - 1;

    if(rbound - lbound + 1 > dl_cap) { res.status = DP_DIAG_OVERFLOW; return; }

    pprev_lb = prev_lb; pprev_rb = prev_rb;
    prev_lb  = cur_lb;  prev_rb  = cur_rb;
  }
  Dct--;

#undef VAL
#undef META

  bool TargetReached = false;
  if(Dct == N + M) {
    if((~m_o & dp::OPTIMAL_BIT) || (m_o & dp::SEQEND_BIT)) {
      TargetReached = true;
      FinishCt      = N + M;
      FinishCDi     = 0;
    } else if(FinishCt == Dct)
      TargetReached = true;
  } else if((m_o & dp::SEQEND_BIT) && xFinishCt != 0) {
    FinishCt  = xFinishCt;
    FinishCDi = xFinishCDi;
  }

  int64_t Aadj = FinishCt <= N ? FinishCt - FinishCDi - 1 : N - FinishCDi - 1;
  int64_t Badj = FinishCt <= N ? FinishCDi - 1 : FinishCt - N + FinishCDi - 1;
  if(~m_o & dp::DIRECTION_BIT) {
    Aadj *= -1;
    Badj *= -1;
  }
  res.Aend           = p.Astart + Aadj;
  res.Bend           = p.Bstart + Badj;
  res.target_reached = TargetReached;
  res.cells          = cells;
  res.diags          = Dct;
  res.max_width      = maxw;
  res.diags_w32      = d32;
  res.diags_w128     = d128;
  res.diags_onchip   = don;
  res.switches       = nswitch;

  if(keep_tb) {
    // generateDelta(): sequential walk, done by one thread.
    int64_t status = DP_OK, nd = 0;
    group_single(g, [&]() {
        int64_t D   = FinishCt;
        int64_t CDi = FinishCDi;
        int64_t Pi  = 0;
        auto node_meta = [&](int64_t d, int64_t cdi, bool& ok) -> uint16_t {
          const int64_t Di = cdi - w.diag_lb[d];
          if(d < 0 || d > Dct || Di < 0 || w.diag_off[d] + Di >= w.diag_off[d + 1]) { ok = false; return 0; }
          return w.tb[w.diag_off[d] + Di];
        };
        bool ok = true;
        int edit = meta_max(node_meta(D, CDi, ok));
        while(ok && D >= 0) {
          const int used = meta_used(node_meta(D, CDi, ok), edit);
          if(!ok) break;
          w.path[Pi++] = (char)edit;
          switch(edit) {
          case dp::DELETE:
            CDi = D-- <= N ? CDi - 1 : CDi;
            break;
          case dp::INSERT:
            CDi = D-- <= N ? CDi : CDi + 1;
            break;
          case dp::MATCH:
            CDi = D <= N ? CDi - 1 : (D == N + 1 ? CDi : CDi + 1);
            D -= 2;
            break;
          case dp::START:
            D = -1;
            break;
          default:
            ok = false;
          }
          edit = used;
        }
        if(!ok) { status = DP_BAD_PATH; return; }
        int64_t Count = 1;
        for(Pi -= 2; Pi >= 0; Pi--) {
          switch(w.path[Pi]) {
          case dp::DELETE:
            w.delta[nd++] = -Count;
            Count = 1;
            break;
          case dp::INSERT:
            w.delta[nd++] = Count;
            Count = 1;
            break;
          case dp::MATCH:
            Count++;
            break;
          case dp::START:
            break;
          default:
            status = DP_BAD_PATH;
            return;
          }
        }
      });
    status = grp_bcast(g, status);
    nd     = grp_bcast(g, nd);
    res.status = (int32_t)status;
    res.ndelta = nd;
  }
}

// The gpu21 kernel
MGPU_HD MGPU_INLINE void dp_run(const group_t& g, const dp_problem& p, const score_tables& T,
                                dp_workspace& w, dp_result& res) {
  dp_run_v<false, 0>(g, p, T, w, res);
}

// Kernel variant chosen with --gpu-dp-kernel
enum dp_kernel_variant { DPK_V0 = 0, DPK_V1 = 1, DPK_V2 = 2 };
// v2: on-chip capacity (nodes per anti-diagonal) of the large problem kernel. With the default break length (200)
// the X-drop band of nucmer is at most ~80 nodes wide, so 128 nodes (10 KB of shared memory) hold it entirely
static const int DP_ONCHIP_NODES = 128;

} // namespace gpu
} // namespace mummer

#endif // __MUMMER_SW_ALIGN_GPU_IMPL_HPP__

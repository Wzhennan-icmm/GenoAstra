// Portable (host + CUDA device) implementation of the essaMEM matching
// algorithms used by nucmer (findMAM / findMEM with K == 1, suffix links
// simulated with ISA/LCP, k-mer lookup table, no child table).
//
// The algorithms are a line by line port of sparseSA.hpp / sparseSA.cpp
// restricted to a range of query positions [a, b) ("chunk"). For MAM,
// the output for a query position depends only on that position, hence
// processing chunks independently produces exactly the same matches, in
// the same order, as the sequential CPU version.
//
// Each chunk has a work budget (number of elementary steps). If the
// budget or the output capacity is exhausted, the chunk reports
// failure and the caller re-processes it (merged with its failing
// neighbors) without limits. This keeps the GPU kernel efficient on
// highly similar sequences (very long matches).

#ifndef __MUMMER_SPARSESA_GPU_IMPL_HPP__
#define __MUMMER_SPARSESA_GPU_IMPL_HPP__

#include "gpu_compat.hpp"

namespace mummer {
namespace gpu {

// Read only view of a sparseSA (K == 1) in some memory space (host or
// device). All pointers refer to the same memory space.
struct sa_index_view {
  const char*     S;        // text
  int64_t         Slen;     // actual text length. S[i] == '$' for i >= Slen
  int64_t         N;        // number of suffixes
  int64_t         logN;
  int64_t         NKm1;
  // Suffix array and inverse. Either 32 bit or 48 bit (lo 32 + hi 16).
  int             is_small;
  const int32_t*  SA32;
  const int32_t*  ISA32;
  const uint32_t* SA_lo;
  const uint16_t* SA_hi;
  const uint32_t* ISA_lo;
  const uint16_t* ISA_hi;
  // LCP: small values in LCPv, values >= 255 in sorted (M_idx, M_val)
  const uint8_t*  LCPv;
  const uint64_t* M_idx;
  const uint32_t* M_val;
  int64_t         M_size;
  // k-mer table: pairs (left, right)
  const uint32_t* KMR;
  int64_t         kMerTableSize;
  int64_t         kMerSize;
  int             hasKmer;
  int             nucleotidesOnly;
};

struct match3 {
  int64_t ref, query, len;
};

// Output sink with fixed capacity
struct match_sink {
  match3* buf;
  int64_t cap;
  int64_t count;
  MGPU_HD MGPU_INLINE bool push(int64_t r, int64_t q, int64_t l, int64_t Plen) {
    if(count >= cap) return false;
    // make_match(): work around essaMEM bug, length clamp to end of query
    int64_t ml = Plen - q;
    if(l < ml) ml = l;
    if(ml < 0) ml = 0;
    buf[count].ref = r; buf[count].query = q; buf[count].len = ml;
    ++count;
    return true;
  }
};

struct interval {
  int64_t depth, start, end;
  MGPU_HD MGPU_INLINE int64_t size() const { return end - start + 1; }
  MGPU_HD MGPU_INLINE void reset(int64_t e) { start = 0; end = e; depth = 0; }
};

// Chunk processing status. CHUNK_UNCLEAN is or-ed to the status when the
// search state at the end of the chunk may differ from a fresh start.
enum chunk_status : int { CHUNK_OK = 0, CHUNK_BUDGET = 1, CHUNK_OVERFLOW = 2, CHUNK_UNCLEAN = 8 };

// True if a search started from scratch at query position a could
// differ from the sequential CPU search arriving at a through suffix
// links: the k-mer lookup table treats any non ACGT character as a
// mismatch, while a suffix link continues through it (possible if the
// reference contains IUPAC codes other than N, as N's are replaced).
MGPU_HD MGPU_INLINE bool suspect_start(const char* P, int64_t Plen, int64_t a, int64_t kMerSize) {
  for(int64_t i = a; i < a + kMerSize && i < Plen; ++i) {
    switch(P[i]) {
    case 'a': case 'c': case 'g': case 't': case 'n':
    case 'A': case 'C': case 'G': case 'T': case 'N':
      break;
    default:
      return true;
    }
  }
  return false;
}

struct sa_algo {
  const sa_index_view v;   // by value: kept in registers / parameter space on the GPU
  int64_t steps;   // elementary steps done
  int64_t budget;  // max steps (<= 0 means unlimited)

  MGPU_HD MGPU_INLINE sa_algo(const sa_index_view& v_, int64_t budget_) : v(v_), steps(0), budget(budget_) { }

  MGPU_HD MGPU_INLINE bool out_of_budget() const { return budget > 0 && steps > budget; }

  MGPU_HD MGPU_INLINE char S(int64_t i) const { return i < v.Slen ? v.S[i] : '$'; }
  MGPU_HD MGPU_INLINE int64_t SA(int64_t i) const {
    return v.is_small ? (int64_t)v.SA32[i] : ((int64_t)v.SA_lo[i] | ((int64_t)v.SA_hi[i] << 32));
  }
  MGPU_HD MGPU_INLINE int64_t ISA(int64_t i) const {
    return v.is_small ? (int64_t)v.ISA32[i] : ((int64_t)v.ISA_lo[i] | ((int64_t)v.ISA_hi[i] << 32));
  }
  // vec_uchar::operator[]
  MGPU_HD MGPU_INLINE int64_t LCP(int64_t idx) const {
    const uint32_t res = v.LCPv[idx];
    if(res != 255) return res;
    const uint64_t sidx = (uint64_t)SA(idx);
    // upper_bound on M_idx for sidx, then one step back
    int64_t lo = 0, hi = v.M_size;
    while(lo < hi) {
      const int64_t mid = lo + ((hi - lo) >> 1);
      if(sidx < v.M_idx[mid]) hi = mid;
      else lo = mid + 1;
    }
    --lo;
    return (int64_t)(uint32_t)(v.M_val[lo] - (uint32_t)(sidx - v.M_idx[lo]));
  }
  MGPU_HD MGPU_INLINE static uint32_t bitadd(char c) {
    switch(c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    }
    return 0xffffffffu;
  }

  // sparseSA::expand_link
  MGPU_HD MGPU_INLINE bool expand_link(interval& link) {
    const int64_t thresh = 2 * link.depth * v.logN;
    int64_t       exp    = 0;
    int64_t       start  = link.start;
    int64_t       end    = link.end;
    while(LCP(start) >= link.depth) {
      exp++;
      if(exp >= thresh) { steps += exp; return false; }
      start--;
    }
    while(end < v.NKm1 && LCP(end + 1) >= link.depth) {
      exp++;
      if(exp >= thresh) { steps += exp; return false; }
      end++;
    }
    steps += exp + 1;
    link.start = start; link.end = end;
    return true;
  }

  // sparseSA::top_down_faster
  MGPU_HD MGPU_INLINE bool top_down_faster(char c, int64_t i, int64_t& start, int64_t& end) {
    int64_t l, r, m, r2 = end, l2 = start, vgl;
    bool found = false;
    const int64_t cmp_with_first = (int64_t)c - (int64_t)S(SA(start) + i);
    const int64_t cmp_with_last  = (int64_t)c - (int64_t)S(SA(end) + i);
    ++steps;
    if(cmp_with_first < 0) {
      l = start + 1; l2 = start;
    } else if(cmp_with_last > 0) {
      l = end + 1; l2 = end;
    } else {
      l = start; r = end;
      if(cmp_with_first == 0) {
        found = true; r2 = r;
      } else {
        while(r - l > 1) {
          ++steps;
          m = (l + r) / 2;
          vgl = (int64_t)c - (int64_t)S(SA(m) + i);
          if(vgl <= 0) {
            if(!found && vgl == 0) {
              found = true;
              l2 = m; r2 = r;
            }
            r = m;
          } else l = m;
        }
        l = r;
      }
      if(!found) {
        l2 = l - 1;
      }
      if(cmp_with_last == 0) {
        l2 = end;
      } else {
        while(r2 - l2 > 1) {
          ++steps;
          m = (l2 + r2) / 2;
          vgl = (int64_t)c - (int64_t)S(SA(m) + i);
          if(vgl < 0) r2 = m;
          else l2 = m;
        }
      }
    }
    start = l;
    end   = l2;
    return l <= l2;
  }

  // sparseSA::traverse. min_len is an int in the original code.
  MGPU_HD MGPU_INLINE void traverse(const char* P, int64_t Plen, int64_t prefix, interval& cur, int min_len) {
    if(v.hasKmer && cur.depth == 0 && min_len >= v.kMerSize) {
      if((uint64_t)(prefix + v.kMerSize) > (uint64_t)Plen) return;
      uint32_t index = 0;
      for(int64_t i = 0; i < v.kMerSize; i++)
        index = (index << 2) | bitadd(P[prefix + i]);
      steps += v.kMerSize;
      if((int64_t)index < v.kMerTableSize && v.KMR[2 * (int64_t)index + 1] > 0) {
        cur.depth = v.kMerSize;
        cur.start = v.KMR[2 * (int64_t)index];
        cur.end   = v.KMR[2 * (int64_t)index + 1];
      } else if((int64_t)index < v.kMerTableSize || v.nucleotidesOnly) {
        return;
      }
    }
    if(cur.depth >= min_len) return;
    while(prefix + cur.depth < Plen) {
      if(cur.start == cur.end) {
        // Unique interval: top_down_faster() reduces to comparing one
        // character. Fast path (same result, much cheaper).
        const int64_t s     = SA(cur.start);
        const int64_t limit = (int64_t)min_len > cur.depth ? (int64_t)min_len : INT64_MAX;
        int64_t       d     = cur.depth;
        while(prefix + d < Plen && d < limit && P[prefix + d] == S(s + d)) ++d;
        steps += ((d - cur.depth) >> 4) + 1;
        cur.depth = d;
        return;
      }
      int64_t start = cur.start, end = cur.end;
      if(top_down_faster(P[prefix + cur.depth], cur.depth, start, end) == false) return;
      cur.depth += 1; cur.start = start; cur.end = end;
      if(cur.depth == min_len) return;
      if(out_of_budget()) return;
    }
  }

  // sparseSA::suffixlink (K == 1)
  MGPU_HD MGPU_INLINE bool suffixlink(interval& m) {
    m.depth -= 1;
    if(m.depth <= 0) return false;
    m.start = ISA(SA(m.start) + 1);
    m.end   = ISA(SA(m.end) + 1);
    return expand_link(m);
  }

  MGPU_HD MGPU_INLINE bool is_leftmaximal(const char* P, int64_t p1, int64_t p2) const {
    return p1 == 0 || p2 == 0 || P[p1 - 1] != S(p2 - 1);
  }

  // State of the MAM search (findMAM_each) between two positions.
  // in_skip: the next step is an iteration of the inner do/while loop.
  struct mam_state {
    interval cur;
    int64_t  prefix;
    int      in_skip;
  };
  MGPU_HD MGPU_INLINE void mam_init(mam_state& st, int64_t a) const {
    st.cur.depth = 0; st.cur.start = 0; st.cur.end = v.N - 1;
    st.prefix  = a;
    st.in_skip = 0;
  }

  // findMAM_each (flip_forward == false, as in nucmer). Continue the search
  // from state st up to position b (excluded). Matches at positions <
  // emit_from are not output. The state can be resumed later with the
  // same result as the uninterrupted sequential algorithm.
  MGPU_HD MGPU_INLINE int mam_run(const char* P, int64_t Plen, mam_state& st, int64_t b, int64_t emit_from, int min_len,
                      match_sink& out) {
    interval& cur    = st.cur;
    int64_t&  prefix = st.prefix;
    while(prefix < b) {
      if(!st.in_skip) {
        traverse(P, Plen, prefix, cur, (int)Plen);
        if(out_of_budget()) return CHUNK_BUDGET;
        if(cur.depth <= 1) { cur.depth = 0; cur.start = 0; cur.end = v.N - 1; prefix++; continue; }
        if(cur.size() == 1 && cur.depth >= min_len && prefix >= emit_from) {
          const int64_t r = SA(cur.start);
          if(is_leftmaximal(P, prefix, r)) {
            if(!out.push(r, prefix, cur.depth, Plen)) return CHUNK_OVERFLOW;
          }
        }
        st.in_skip = 1;
      }
      // do { ... } while(cur.depth > 0 && cur.size() == 1);
      while(true) {
        cur.depth = cur.depth - 1;
        cur.start = ISA(SA(cur.start) + 1);
        cur.end   = ISA(SA(cur.end) + 1);
        prefix++;
        ++steps;
        if(cur.depth == 0 || !expand_link(cur)) {
          cur.depth = 0; cur.start = 0; cur.end = v.N - 1;
          st.in_skip = 0;
          break;
        }
        if(!(cur.depth > 0 && cur.size() == 1)) { st.in_skip = 0; break; }
        if(prefix >= b) break; // resume later inside the loop
      }
      if(out_of_budget()) return CHUNK_BUDGET;
    }
    return CHUNK_OK;
  }

  // MAM search of a chunk [a, b) started from scratch.
  MGPU_HD MGPU_INLINE int mam_chunk(const char* P, int64_t Plen, int64_t a, int64_t b, int min_len, match_sink& out) {
    mam_state st;
    mam_init(st, a);
    return mam_run(P, Plen, st, b, a, min_len, out);
  }

  // sparseSA::find_Lmaximal (K == 1, sparseMult == 1)
  MGPU_HD MGPU_INLINE bool find_Lmaximal(const char* P, int64_t Plen, int64_t prefix, int64_t i, int64_t len,
                                         int min_len, match_sink& out) {
    ++steps;
    if(prefix == 0 || i == 0 || P[prefix - 1] != S(i - 1)) {
      if(len >= min_len)
        return out.push(i, prefix, len, Plen);
      return true;
    }
    return true;
  }

  // sparseSA::collectMEMs_each
  MGPU_HD MGPU_INLINE bool collectMEMs(const char* P, int64_t Plen, int64_t prefix, interval mli, interval xmi, int min_len,
                           match_sink& out) {
    for(int64_t i = xmi.start; i <= xmi.end; i++)
      if(!find_Lmaximal(P, Plen, prefix, SA(i), xmi.depth, min_len, out)) return false;

    if(mli.start == xmi.start && mli.end == xmi.end) return true;

    while(xmi.depth >= mli.depth) {
      if(xmi.end + 1 < v.N) {
        const int64_t l1 = LCP(xmi.start), l2 = LCP(xmi.end + 1);
        xmi.depth = l1 > l2 ? l1 : l2;
      } else
        xmi.depth = LCP(xmi.start);

      if(xmi.depth >= mli.depth) {
        while(LCP(xmi.start) >= xmi.depth) {
          xmi.start--;
          if(!find_Lmaximal(P, Plen, prefix, SA(xmi.start), xmi.depth, min_len, out)) return false;
        }
        while(xmi.end + 1 < v.N && LCP(xmi.end + 1) >= xmi.depth) {
          xmi.end++;
          if(!find_Lmaximal(P, Plen, prefix, SA(xmi.end), xmi.depth, min_len, out)) return false;
        }
      }
      if(out_of_budget()) return true; // caller checks budget
    }
    return true;
  }

  // State of the MEM search (findMEM_k_each) between two positions.
  // 'clean' is false when the suffix link of xmi failed: xmi is then not
  // a proper LCP interval and the CPU algorithm may produce different
  // results than a search started from scratch. In that case the next
  // positions must be processed sequentially, carrying the state.
  struct mem_state {
    interval mli, xmi;
    int64_t  prefix;
    int      clean;
  };
  MGPU_HD MGPU_INLINE void mem_init(mem_state& st, int64_t a) const {
    st.mli.reset(v.N - 1);
    st.xmi.reset(v.N - 1);
    st.prefix = a;
    st.clean  = 1;
  }

  // findMEM_k_each with k == 0, K == 1, sparseMult == 1, hasSufLink.
  // Continue the search from state st up to position b (excluded). Matches
  // at positions < emit_from are not output.
  MGPU_HD MGPU_INLINE int mem_run(const char* P, int64_t Plen, mem_state& st, int64_t b, int64_t emit_from, int min_len,
                      match_sink& out) {
    const int min_lenK = min_len; // min_len - (sparseMult*K - 1)
    interval& mli = st.mli;
    interval& xmi = st.xmi;
    int64_t&  prefix = st.prefix;

    while(prefix < b && prefix <= Plen - min_lenK) {
      traverse(P, Plen, prefix, mli, min_lenK);
      if(out_of_budget()) return CHUNK_BUDGET;
      if(mli.depth > xmi.depth) { xmi = mli; st.clean = 1; }
      if(mli.depth <= 1) { mli.reset(v.N - 1); xmi.reset(v.N - 1); st.clean = 1; prefix += 1; continue; }

      if(mli.depth >= min_lenK) {
        traverse(P, Plen, prefix, xmi, (int)Plen);
        if(out_of_budget()) return CHUNK_BUDGET;
        if(prefix >= emit_from) {
          if(!collectMEMs(P, Plen, prefix, mli, xmi, min_len, out)) return CHUNK_OVERFLOW;
        } else {
          // Nothing to output, but count the work
          collect_count_only(prefix, mli, xmi);
        }
        if(out_of_budget()) return CHUNK_BUDGET;
        prefix += 1;
        bool succes = suffixlink(mli);
        if(succes && !suffixlink(xmi)) st.clean = 0;
        if(!succes) { mli.reset(v.N - 1); xmi.reset(v.N - 1); st.clean = 1; continue; }
      } else {
        prefix += 1;
        bool succes = suffixlink(mli);
        if(!succes) { mli.reset(v.N - 1); xmi.reset(v.N - 1); st.clean = 1; continue; }
        xmi = mli;
        st.clean = 1;
      }
    }
    return CHUNK_OK;
  }

  // collectMEMs() does not modify the state: when the output is not
  // wanted, skip it entirely (only account for some work).
  MGPU_HD MGPU_INLINE void collect_count_only(int64_t, const interval&, const interval& xmi) {
    steps += xmi.end - xmi.start + 1;
  }

  // MEM search of a chunk [a, b) started from scratch.
  MGPU_HD MGPU_INLINE int mem_chunk(const char* P, int64_t Plen, int64_t a, int64_t b, int min_len, match_sink& out,
                        int& end_clean) {
    mem_state st;
    mem_init(st, a);
    const int r = mem_run(P, Plen, st, b, a, min_len, out);
    end_clean = st.clean;
    return r;
  }
};

} // namespace gpu
} // namespace mummer

#endif // __MUMMER_SPARSESA_GPU_IMPL_HPP__

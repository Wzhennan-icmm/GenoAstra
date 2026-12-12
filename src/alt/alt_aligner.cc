// minimap2 / Winnowmap2 dependent part of the alternative aligners and
// chaining modules: versions, repetitive k-mer counting for Winnowmap2, and
// chaining of MUMmer anchors. (The conversion of the alignments to MUMmer
// alignments and their output are in alt_align.cc.)

#include <algorithm>
#include <atomic>
#include <cmath>
#include <iostream>
#include <map>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <thread>
#include <unordered_map>

#include <zlib.h>

#include <mummer/alt_aligners.hpp>
#include <mummer/postnuc.hh>
#include <mummer/nucmer.hpp>
#include "alt_internal.hpp"

namespace mummer {
namespace alt {

bool available() { return true; }

std::string versions() {
  return "minimap2 " + mm2_version() + ", Winnowmap " + wm2_version();
}

//
// Repetitive k-mers (meryl count k=K + meryl print greater-than distinct=F)
//
namespace {
inline int nt4(char c) {
  switch(c) {
  case 'A': case 'a': return 0;
  case 'C': case 'c': return 1;
  case 'G': case 'g': return 2;
  case 'T': case 't': return 3;
  }
  return 4;
}

inline uint64_t kmer_hash(uint64_t x) {
  x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33;
  return x;
}

// Canonical k-mers (min of forward / reverse complement 2-bit encodings,
// like Winnowmap2's encodeKmer) of all sequences, belonging to partition p
template<typename F>
void scan_kmers(const std::vector<const std::string*>& seqs, int k, uint64_t P, uint64_t p, F f) {
  const uint64_t mask   = k < 32 ? ((uint64_t)1 << (2 * k)) - 1 : ~(uint64_t)0;
  const int      shift1 = 2 * (k - 1);
  for(const std::string* s : seqs) {
    uint64_t fw = 0, rc = 0;
    int      l = 0;
    for(char ch : *s) {
      const int c = nt4(ch);
      if(c > 3) { l = 0; fw = rc = 0; continue; }
      fw = ((fw << 2) | c) & mask;
      rc = (rc >> 2) | ((uint64_t)(3 ^ c) << shift1);
      if(++l < k) continue;
      const uint64_t m = fw < rc ? fw : rc;
      if(P == 1 || (kmer_hash(m) & (P - 1)) == p) f(m);
    }
  }
}
} // namespace

std::vector<uint64_t> repetitive_kmers(const std::vector<const std::string*>& seqs, int k, double frac,
                                       int threads, size_t mem, uint64_t* threshold, uint64_t* n_distinct) {
  if(k < 1 || k > 31) throw std::runtime_error("k-mer size must be in [1, 31]");
  if(threads < 1) threads = 1;
  uint64_t total = 0;
  for(auto s : seqs) total += s->size();
  // Partitions such that 'threads' partitions fit in memory
  uint64_t P = 1;
  while((double)total * sizeof(uint64_t) * threads / P > (double)mem && P < (1 << 16)) P <<= 1;
  if(P < (uint64_t)threads && total > (1 << 24)) {
    while(P < (uint64_t)threads) P <<= 1;
  }

  std::map<uint64_t, uint64_t> histo; // count -> number of distinct k-mers
  uint64_t                     distinct = 0;
  std::mutex                   mtx;
  std::vector<std::pair<uint64_t, uint32_t>> kept; // P == 1: all (k-mer, count)

  auto count_partition = [&](uint64_t p, bool collect, uint64_t T, std::vector<uint64_t>* res) {
    std::vector<uint64_t> v;
    v.reserve(total / P + total / (4 * P) + 16);
    scan_kmers(seqs, k, P, p, [&](uint64_t m) { v.push_back(m); });
    std::sort(v.begin(), v.end());
    std::map<uint64_t, uint64_t> lh;
    std::vector<uint64_t> lres;
    uint64_t ld = 0;
    for(size_t i = 0; i < v.size();) {
      size_t j = i + 1;
      while(j < v.size() && v[j] == v[i]) ++j;
      const uint64_t c = j - i;
      if(collect) {
        if(c > T) lres.push_back(v[i]);
      } else {
        ++lh[c];
        ++ld;
        if(P == 1) kept.push_back({ v[i], (uint32_t)std::min<uint64_t>(c, UINT32_MAX) });
      }
      i = j;
    }
    std::lock_guard<std::mutex> lk(mtx);
    if(collect) {
      res->insert(res->end(), lres.begin(), lres.end());
    } else {
      for(const auto& kv : lh) histo[kv.first] += kv.second;
      distinct += ld;
    }
  };

  auto run_all = [&](bool collect, uint64_t T, std::vector<uint64_t>* res) {
    std::atomic<uint64_t> next(0);
    std::vector<std::thread> ths;
    const int nt = (int)std::min<uint64_t>(threads, P);
    for(int t = 0; t < nt; ++t)
      ths.emplace_back([&]() {
          uint64_t p;
          while((p = next++) < P) count_partition(p, collect, T, res);
        });
    for(auto& th : ths) th.join();
  };

  run_all(false, 0, nullptr);

  // Threshold, as meryl: smallest count value at which the cumulative
  // number of distinct k-mers reaches frac * distinct
  const uint64_t target = (uint64_t)(frac * (double)distinct);
  uint64_t T = 0, cum = 0;
  for(const auto& kv : histo) {
    cum += kv.second;
    if(cum >= target) { T = kv.first; break; }
  }

  std::vector<uint64_t> res;
  if(P == 1) {
    for(const auto& kc : kept)
      if(kc.second > T) res.push_back(kc.first);
  } else {
    run_all(true, T, &res);
  }
  std::sort(res.begin(), res.end());
  if(threshold) *threshold = T;
  if(n_distinct) *n_distinct = distinct;
  return res;
}

//
// Chaining of MUMmer anchors with minimap2 / Winnowmap2
//
std::vector<chain_t> chain_anchors(const chain_options& o, const std::vector<anchor>& anchors) {
  std::vector<chain_t> chains;
  if(anchors.empty()) return chains;
  // The chaining of minimap2 is designed for anchors of equal length (k-mer
  // seeds): its score credits each step with the span of the previous
  // anchor. The MUMs / MEMs are therefore tiled with seeds of length
  // seed_len (the last seed of a match is aligned with the end of the
  // match), like the minimizer hits along an exact match in minimap2. The
  // chaining score of a match is then its length.
  struct piece { uint64_t x, y; size_t anchor; int64_t off, len; };
  std::vector<piece> pieces;
  const int64_t s = std::max(1, std::min(o.seed_len, 255));
  for(size_t i = 0; i < anchors.size(); ++i) {
    const anchor& a = anchors[i];
    if(a.rpos + a.len > INT32_MAX || a.qpos + a.len > INT32_MAX)
      throw std::runtime_error("sequence too long for minimap2 chaining (> 2^31)");
    auto add = [&](int64_t off, int64_t l) {
      piece p;
      p.x = ((uint64_t)a.rid << 32) | (uint64_t)(a.rpos + off + l - 1);
      p.y = ((uint64_t)l << 32) | (uint64_t)(a.qpos + off + l - 1);
      p.anchor = i; p.off = off; p.len = l;
      pieces.push_back(p);
    };
    if(a.len <= s) { add(0, a.len); continue; }
    int64_t off = 0;
    for( ; off + s <= a.len; off += s) add(off, s);
    if(off < a.len) add(a.len - s, s); // last seed, aligned to the end
  }
  std::sort(pieces.begin(), pieces.end(), [](const piece& a, const piece& b) {
      return a.x < b.x || (a.x == b.x && a.y < b.y);
    });
  std::vector<uint64_t> xy(2 * pieces.size()), u;
  for(size_t i = 0; i < pieces.size(); ++i) { xy[2 * i] = pieces[i].x; xy[2 * i + 1] = pieces[i].y; }

  switch(o.type) {
  case CHAIN_MM2_DP:  mm2_lchain(false, o, xy, u); break;
  case CHAIN_MM2_RMQ: mm2_lchain(true, o, xy, u); break;
  case CHAIN_WM2_DP:  wm2_lchain(o, xy, u); break;
  default: throw std::runtime_error("invalid chaining method");
  }

  // Map back the (x, y) of the chained pieces to the pieces (sorted)
  auto find_piece = [&](uint64_t x, uint64_t y) -> const piece* {
    auto it = std::lower_bound(pieces.begin(), pieces.end(), std::make_pair(x, y),
                               [](const piece& p, const std::pair<uint64_t, uint64_t>& v) {
                                 return p.x < v.first || (p.x == v.first && p.y < v.second);
                               });
    return it != pieces.end() && it->x == x && it->y == y ? &*it : nullptr;
  };

  size_t k = 0;
  for(uint64_t c : u) {
    const size_t n = (uint32_t)c;
    chain_t ch;
    ch.score = c >> 32;
    ch.rid   = xy[2 * k] >> 32;
    // Merge consecutive pieces of the same anchor, then clip overlaps
    int64_t prev_rend = -1, prev_qend = -1; // inclusive ends of previous kept piece
    for(size_t i = k; i < k + n; ++i) {
      const piece* p = find_piece(xy[2 * i], xy[2 * i + 1]);
      if(!p) continue;
      const anchor& a = anchors[p->anchor];
      const int64_t rs = a.rpos + p->off, qs = a.qpos + p->off;
      if(!ch.pieces.empty() && ch.pieces.back().anchor == p->anchor &&
         p->off <= ch.pieces.back().off + ch.pieces.back().len) {
        // next seed of the same match (contiguous or overlapping): extend
        auto& b = ch.pieces.back();
        b.len = std::max(b.off + b.len, p->off + p->len) - b.off;
      } else {
        const int64_t clip = std::max<int64_t>(0, std::max(prev_rend - rs + 1, prev_qend - qs + 1));
        if(clip >= p->len) continue; // contained in the previous piece
        ch.pieces.push_back({ p->anchor, p->off + clip, p->len - clip });
      }
      prev_rend = rs + p->len - 1;
      prev_qend = qs + p->len - 1;
    }
    k += n;
    if(!ch.pieces.empty()) chains.push_back(std::move(ch));
  }
  std::stable_sort(chains.begin(), chains.end(), [](const chain_t& a, const chain_t& b) { return a.score > b.score; });
  return chains;
}

} // namespace alt
} // namespace mummer

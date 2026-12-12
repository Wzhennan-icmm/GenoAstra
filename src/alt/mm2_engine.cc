// minimap2 engine for nucmer --aligner minimap2, and minimap2 chaining
// (lchain.c) for nucmer --chain minimap2 / minimap2-rmq.
// Uses the vendored minimap2 sources (third_party/minimap2).

#include <mummer/alt_aligners.hpp>
#include "alt_internal.hpp"

#include "minimap.h"
#include "mmpriv.h"
#include "kalloc.h"
#include "kthread.h"

#include "engine_impl.hpp"

namespace mummer {
namespace alt {

std::string mm2_version() { return MM_VERSION; }

namespace {
struct mm2_worker {
  const mm_idx_t*            mi;
  const mm_mapopt_t*         opt;
  mm_bseq1_t*                seqs;
  std::vector<mm_tbuf_t*>*   tbufs;
  std::vector<query_result>* res;
  bool                       want_paf;
};

void mm2_map_one(void* data, long i, int tid) {
  mm2_worker&   w = *static_cast<mm2_worker*>(data);
  mm_tbuf_t*    b = (*w.tbufs)[tid];
  mm_bseq1_t&   t = w.seqs[i];
  query_result& q = (*w.res)[i];
  int           n_reg = 0;
  mm_reg1_t*    regs = mm_map(w.mi, t.l_seq, t.seq, &n_reg, b, w.opt, t.name);
  q.name = t.name;
  q.seq.assign(t.seq, t.l_seq);
  kstring_t s = { 0, 0, 0 };
  for(int j = 0; j < n_reg; ++j) {
    const mm_reg1_t& r = regs[j];
    if((w.opt->flag & MM_F_NO_PRINT_2ND) && r.id != r.parent) continue;
    q.hits.push_back(make_hit(r));
    if(w.want_paf) {
      s.l = 0;
      mm_write_paf3(&s, w.mi, &t, &r, b->km, w.opt->flag, b->rep_len);
      q.paf.append(s.s, s.l);
      q.paf += '\n';
    }
  }
  free(s.s);
  for(int j = 0; j < n_reg; ++j) free(regs[j].p);
  free(regs);
}
} // namespace

int mm2_run(const engine_options& o, const char* ref_file, const char* qry_file,
            index_callback on_index, batch_callback on_batch) {
  mm_idxopt_t iopt;
  mm_mapopt_t mopt;
  mm_verbose = o.verbose >= 2 ? 3 : 1;
  mm_realtime0 = realtime();
  mm_set_opt(0, &iopt, &mopt);
  if(mm_set_opt(o.preset.c_str(), &iopt, &mopt) < 0)
    throw std::runtime_error("unknown minimap2 preset '" + o.preset + "'");
  mopt.flag |= MM_F_CIGAR | MM_F_OUT_CG; // like minimap2 -c
  apply_extra(iopt, mopt, o.extra, [](mm_mapopt_t& m, long v) { m.bw_long = v; }, MM_F_NO_PRINT_2ND);
  iopt.batch_size = 0x7fffffffffffffffULL; // whole reference in one index
  if(mm_check_opt(&iopt, &mopt) < 0)
    throw std::runtime_error("invalid minimap2 options");

  mm_idx_reader_t* r = mm_idx_reader_open(ref_file, &iopt, 0);
  if(!r) throw std::runtime_error(std::string("can't open reference '") + ref_file + "'");
  mm_idx_t* mi = mm_idx_reader_read(r, o.threads);
  mm_idx_reader_close(r);
  if(!mi) throw std::runtime_error(std::string("empty reference '") + ref_file + "'");
  mm_mapopt_update(&mopt, mi);

  std::vector<ref_seq> refs(mi->n_seq);
  for(uint32_t i = 0; i < mi->n_seq; ++i)
    refs[i] = { mi->seq[i].name, (int64_t)mi->seq[i].len };
  on_index(refs);

  mm_bseq_file_t* fp = mm_bseq_open(qry_file);
  if(!fp) {
    mm_idx_destroy(mi);
    throw std::runtime_error(std::string("can't open query '") + qry_file + "'");
  }
  const int nt = o.threads > 0 ? o.threads : 1;
  std::vector<mm_tbuf_t*> tbufs(nt);
  for(auto& b : tbufs) b = mm_tbuf_init();
  int n = 0;
  mm_bseq1_t* seqs;
  while((seqs = mm_bseq_read(fp, mopt.mini_batch_size, 0, &n)) != 0 && n > 0) {
    std::vector<query_result> res(n);
    mm2_worker w = { mi, &mopt, seqs, &tbufs, &res, o.want_paf };
    kt_for(nt, mm2_map_one, &w, n);
    on_batch(res);
    for(int i = 0; i < n; ++i) {
      free(seqs[i].seq); free(seqs[i].name); free(seqs[i].qual); free(seqs[i].comment);
    }
    free(seqs);
  }
  for(auto& b : tbufs) mm_tbuf_destroy(b);
  mm_bseq_close(fp);
  mm_idx_destroy(mi);
  return 0;
}

// Chaining with minimap2 (lchain.c). a: anchors (x, y pairs), modified.
// Returns the chains in u (score << 32 | number of anchors), the anchors
// of the chains concatenated in a.
void mm2_lchain(bool rmq, const chain_options& c, std::vector<uint64_t>& xy, std::vector<uint64_t>& u) {
  const int64_t n = xy.size() / 2;
  u.clear();
  if(n == 0) return;
  mm128_t* a = (mm128_t*)kmalloc(0, n * sizeof(mm128_t));
  for(int64_t i = 0; i < n; ++i) { a[i].x = xy[2 * i]; a[i].y = xy[2 * i + 1]; }
  const float chn_pen_gap  = c.gap_scale * 0.01f * c.seed_len;
  const float chn_pen_skip = 0.0f;
  int       n_u = 0;
  uint64_t* uu  = 0;
  mm128_t*  b;
  if(rmq)
    b = mg_lchain_rmq(c.max_gap, c.rmq_inner, c.bw, c.max_skip, c.rmq_cap, c.min_cnt, c.min_score,
                      chn_pen_gap, chn_pen_skip, n, a, &n_u, &uu, 0);
  else
    b = mg_lchain_dp(c.max_gap, c.max_gap, c.bw, c.max_skip, c.max_iter, c.min_cnt, c.min_score,
                     chn_pen_gap, chn_pen_skip, 0, 1, n, a, &n_u, &uu, 0);
  // Re-chain / long-join, as minimap2 mm_map_frag() does for long
  // sequences (asm presets: bw_long = 100k): chain again the anchors of the
  // chains with the large band width, joining the fragments of a long
  // collinear region split by the first pass.
  if(c.bw_long > c.bw && n_u > 1 && b) {
    const int32_t st = (int32_t)b[0].y, en = (int32_t)b[(int32_t)uu[0] - 1].y;
    if(c.qlen - (en - st) > c.rmq_rescue_size || en - st > c.qlen * c.rmq_rescue_ratio) {
      int64_t n_a = 0;
      for(int i = 0; i < n_u; ++i) n_a += (int32_t)uu[i];
      kfree(0, uu); uu = 0;
      radix_sort_128x(b, b + n_a);
      b = mg_lchain_rmq(c.max_gap, c.rmq_inner, c.bw_long, c.max_skip, c.rmq_cap, c.min_cnt, c.min_score,
                        chn_pen_gap, chn_pen_skip, n_a, b, &n_u, &uu, 0);
    }
  }
  int64_t tot = 0;
  for(int i = 0; i < n_u; ++i) tot += (uint32_t)uu[i];
  u.assign(uu, uu + n_u);
  xy.resize(2 * tot);
  for(int64_t i = 0; i < tot; ++i) { xy[2 * i] = b[i].x; xy[2 * i + 1] = b[i].y; }
  kfree(0, b);
  kfree(0, uu);
}

} // namespace alt
} // namespace mummer

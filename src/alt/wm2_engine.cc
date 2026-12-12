// Winnowmap2 engine for nucmer --aligner winnowmap2, and Winnowmap2
// chaining (chain.c) for nucmer --chain winnowmap2.
// Uses the vendored Winnowmap2 sources (third_party/winnowmap2), compiled as
// C++ with all their global names prefixed by wm2_ (wm2_prefix.h), so that
// they can coexist with minimap2 in the same program.

#include <mummer/alt_aligners.hpp>
#include "alt_internal.hpp"

#include "wm2_prefix.h"
#include "minimap.h"
#include "mmpriv.h"
#include "kalloc.h"
#include "kthread.h"

#include "engine_impl.hpp"

namespace mummer {
namespace alt {

std::string wm2_version() { return "2.03"; }

namespace {
// Mirror of the (private) struct mm_tbuf_s of Winnowmap2 map.c, to read
// rep_len for the PAF output, as Winnowmap2 does.
struct wm2_tbuf_mirror {
  void* km;
  int   rep_len, frag_gap;
};

struct wm2_worker {
  const mm_idx_t*            mi;
  const mm_mapopt_t*         opt;
  mm_bseq1_t*                seqs;
  std::vector<mm_tbuf_t*>*   tbufs;
  std::vector<query_result>* res;
  bool                       want_paf;
};

void wm2_map_one(void* data, long i, int tid) {
  wm2_worker&      w = *static_cast<wm2_worker*>(data);
  mm_tbuf_t*       b = (*w.tbufs)[tid];
  wm2_tbuf_mirror* bm = reinterpret_cast<wm2_tbuf_mirror*>(b);
  mm_bseq1_t&      t = w.seqs[i];
  query_result&    q = (*w.res)[i];
  int              n_reg = 0;
  mm_reg1_t*       regs = mm_map(w.mi, t.l_seq, t.seq, &n_reg, b, w.opt, t.name);
  q.name = t.name;
  q.seq.assign(t.seq, t.l_seq);
  kstring_t s = { 0, 0, 0 };
  for(int j = 0; j < n_reg; ++j) {
    const mm_reg1_t& r = regs[j];
    if((w.opt->flag & MM_F_NO_PRINT_2ND) && r.id != r.parent) continue;
    q.hits.push_back(make_hit(r));
    if(w.want_paf) {
      s.l = 0;
      mm_write_paf3(&s, w.mi, &t, &r, bm->km, w.opt->flag, bm->rep_len);
      q.paf.append(s.s, s.l);
      q.paf += '\n';
    }
  }
  free(s.s);
  for(int j = 0; j < n_reg; ++j) free(regs[j].p);
  free(regs);
}

void wm2_set_opts(const std::string& preset, mm_idxopt_t& iopt, mm_mapopt_t& mopt) {
  mm_set_opt(0, &iopt, &mopt);
  if(mm_set_opt(preset.c_str(), &iopt, &mopt) < 0)
    throw std::runtime_error("unknown Winnowmap2 preset '" + preset + "'");
}
} // namespace

int wm2_preset_k(const std::string& preset) {
  mm_idxopt_t iopt;
  mm_mapopt_t mopt;
  wm2_set_opts(preset, iopt, mopt);
  return iopt.k;
}

int wm2_run(const engine_options& o, const char* ref_file, const char* qry_file,
            index_callback on_index, batch_callback on_batch) {
  mm_idxopt_t iopt;
  mm_mapopt_t mopt;
  mm_verbose = o.verbose >= 2 ? 3 : 1;
  mm_realtime0 = realtime();
  wm2_set_opts(o.preset, iopt, mopt);
  mopt.flag |= MM_F_CIGAR | MM_F_OUT_CG; // like winnowmap -c
  apply_extra(iopt, mopt, o.extra, [](mm_mapopt_t&, long) { }, MM_F_NO_PRINT_2ND);
  iopt.batch_size = 0x7fffffffffffffffULL; // whole reference in one index
  if(mm_check_opt(&iopt, &mopt) < 0)
    throw std::runtime_error("invalid Winnowmap2 options");

  // Repetitive k-mers: from a file (meryl output) or given in memory
  const char* kfile = nullptr;
  if(!o.wm_kmers_file.empty()) {
    kfile = o.wm_kmers_file.c_str();
  } else {
    if(!o.wm_kmers) throw std::runtime_error("Winnowmap2: no repetitive k-mers");
    mm_idx_set_downweighted_kmers(o.wm_kmers->data(), o.wm_kmers->size());
  }
  mopt.kmer_freq_filename = kfile;

  mm_idx_reader_t* r = mm_idx_reader_open(ref_file, &iopt, 0);
  if(!r) throw std::runtime_error(std::string("can't open reference '") + ref_file + "'");
  mm_idx_t* mi = mm_idx_reader_read(r, o.threads, kfile);
  mm_idx_reader_close(r);
  mm_idx_set_downweighted_kmers(nullptr, 0);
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
    wm2_worker w = { mi, &mopt, seqs, &tbufs, &res, o.want_paf };
    kt_for(nt, wm2_map_one, &w, n);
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

// Chaining with Winnowmap2 (chain.c, minimap2 2.17 algorithm with
// average anchor span based gap cost).
void wm2_lchain(const chain_options& c, std::vector<uint64_t>& xy, std::vector<uint64_t>& u) {
  const int64_t n = xy.size() / 2;
  u.clear();
  if(n == 0) return;
  mm128_t* a = (mm128_t*)kmalloc(0, n * sizeof(mm128_t));
  for(int64_t i = 0; i < n; ++i) { a[i].x = xy[2 * i]; a[i].y = xy[2 * i + 1]; }
  int       n_u = 0;
  uint64_t* uu  = 0;
  mm128_t*  b = mm_chain_dp(c.max_gap, c.max_gap, c.max_gap, c.bw, c.max_skip, c.max_iter, c.min_cnt, c.min_score,
                            c.gap_scale > 0 ? c.gap_scale : 1.0f, 0, 1, n, a, &n_u, &uu, 0);
  int64_t tot = 0;
  for(int i = 0; i < n_u; ++i) tot += (uint32_t)uu[i];
  u.assign(uu, uu + n_u);
  xy.resize(2 * tot);
  for(int64_t i = 0; i < tot; ++i) { xy[2 * i] = b[i].x; xy[2 * i + 1] = b[i].y; }
  if(b) kfree(0, b);
  if(uu) kfree(0, uu);
}

} // namespace alt
} // namespace mummer

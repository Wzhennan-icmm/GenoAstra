// Alternative whole genome alignment engines for nucmer:
//   --aligner minimap2    minimizer seeding, chaining and ksw2 extension of minimap2
//   --aligner winnowmap2  weighted minimizers + minimal confidently alignable
//                         substrings (SV aware mode) of Winnowmap2
//   --aligner lastz       LASTZ (spaced seeds, gapped X-drop extension),
//                         run in parallel by worker processes (see
//                         lastz_parallel.hpp)
// The results are converted to MUMmer alignments, so the delta / SAM output
// is usable by all the MUMmer tools (delta-filter, show-coords, show-snps,
// mummerplot, dnadiff...).
//
// And alternative collinearity (chaining) modules for the MUMmer pipeline:
//   --chain minimap2 | minimap2-rmq | winnowmap2
// which replace the mgaps clustering of the MUMs / MEMs by the chaining
// dynamic programming of minimap2 or Winnowmap2.

#ifndef __MUMMER_ALT_ALIGNERS_HPP__
#define __MUMMER_ALT_ALIGNERS_HPP__

#include <cstdint>
#include <functional>
#include <ostream>
#include <string>
#include <vector>

namespace mummer {
namespace alt {

// True if the minimap2 / Winnowmap2 engines were compiled in
bool available();
std::string versions();
// True if the LASTZ executable (mummer-lastz) was found
bool lastz_available(std::string* path = nullptr, std::string* tried = nullptr);
std::string lastz_version();

//
// Alignment engines
//
enum engine_type { MINIMAP2, WINNOWMAP2, LASTZ };

struct options {
  engine_type engine      = MINIMAP2;
  std::string preset      = "asm10"; // asm5, asm10, asm20 (LASTZ: default, fast, ...)
  int         threads     = 2;
  bool        primary_only = false;  // drop secondary alignments
  long        min_len     = 0;       // minimum alignment length to output
  // Winnowmap2: repetitive k-mers. Either a file (meryl print output) or
  // computed from the reference (top 1 - kmer_frac most frequent k-mers,
  // same definition as "meryl print greater-than distinct=kmer_frac").
  std::string wm_kmers_file;
  double      wm_kmer_frac = 0.9998;
  size_t      kmer_mem     = (size_t)4 << 30; // memory for k-mer counting
  // Extra engine options, minimap2 command line syntax (e.g. "-N 20 -p 0.5")
  // or LASTZ options (e.g. "--step=10 --chain")
  std::string extra;
  int         verbose      = 1;
  // LASTZ: directory of the temporary files ("": $TMPDIR or /tmp)
  std::string tmpdir;
  bool        keep_tmp     = false;
};

struct output {
  std::ostream* delta = nullptr;     // MUMmer delta records (without the 2 header lines)
  std::ostream* sam   = nullptr;     // SAM (MUMmer writer)
  bool          sam_long = false;
  std::ostream* paf   = nullptr;     // native PAF of the engine
  // Called with the reference names and lengths before the alignments are
  // output (e.g. to write a SAM header)
  std::function<void(const std::vector<std::pair<std::string, int64_t>>&)> on_refs;
};

// Align all the sequences of qry_file to ref_file. Returns 0 on success.
int align_files(const options& opts, const std::string& ref_file, const std::string& qry_file, output& out);

//
// Engine interface (one implementation per engine, in separate
// translation units because minimap2 and Winnowmap2 share their API names)
//
struct ref_seq {
  std::string name;
  int64_t     len;
};

struct hit {
  int32_t               rid;
  int64_t               rs, re;  // reference [rs, re), 0-based
  int64_t               qs, qe;  // query [qs, qe), 0-based, forward strand
  bool                  rev;
  bool                  primary;
  int                   mapq;
  std::vector<uint32_t> cigar;   // len << 4 | op, op in MIDNSHP=X
};

struct query_result {
  std::string      name;
  std::string      seq;
  std::vector<hit> hits;
  std::string      paf;          // PAF lines, if requested
};

struct engine_options {
  std::string                  preset;
  int                          threads;
  bool                         want_paf;
  std::string                  extra;
  int                          verbose;
  const std::vector<uint64_t>* wm_kmers = nullptr; // Winnowmap2 in memory k-mers
  std::string                  wm_kmers_file;      // or file
  std::string                  tmpdir;             // LASTZ temporary files
  bool                         keep_tmp = false;
};

typedef std::function<void(const std::vector<ref_seq>&)>    index_callback;
typedef std::function<void(std::vector<query_result>&)>     batch_callback;

int mm2_run(const engine_options& o, const char* ref_file, const char* qry_file,
            index_callback on_index, batch_callback on_batch);
int wm2_run(const engine_options& o, const char* ref_file, const char* qry_file,
            index_callback on_index, batch_callback on_batch);
int lz_run(const engine_options& o, const char* ref_file, const char* qry_file,
           index_callback on_index, batch_callback on_batch);
// LASTZ options of a preset ("default", "fast", ...); throws if unknown
std::string lz_preset_options(const std::string& preset);
// k-mer size used by the Winnowmap2 preset
int wm2_preset_k(const std::string& preset);
std::string mm2_version();
std::string wm2_version();

// Repetitive k-mers of a set of sequences: canonical k-mers (encoded like
// Winnowmap2's encodeKmer) whose count is greater than the count at which
// 'frac' of the distinct k-mers have a lower or equal count. Sorted.
std::vector<uint64_t> repetitive_kmers(const std::vector<const std::string*>& seqs, int k, double frac,
                                       int threads, size_t mem, uint64_t* threshold = nullptr,
                                       uint64_t* n_distinct = nullptr);

//
// Chaining modules (collinearity) for the MUMmer pipeline
//
enum chain_type { CHAIN_MGAPS, CHAIN_MM2_DP, CHAIN_MM2_RMQ, CHAIN_WM2_DP };

struct chain_options {
  chain_type type        = CHAIN_MGAPS;
  int        max_gap     = 10000;  // max gap between anchors (minimap2 -g)
  int        bw          = 1000;   // band width (minimap2 -r)
  int        bw_long     = 100000; // band width of the long-join re-chaining (minimap2 -r ,NUM); 0: none
  int        rmq_rescue_size  = 1000;  // minimap2 rmq_rescue_size
  float      rmq_rescue_ratio = 0.1f;  // minimap2 rmq_rescue_ratio
  int64_t    qlen        = 0;      // query length (set by nucmer, for the long-join test)
  int        min_score   = 65;     // min chaining score (nucmer -c)
  int        min_cnt     = 1;      // min number of anchors
  int        max_skip    = 25;     // minimap2 --max-chain-skip
  int        max_iter    = 5000;   // minimap2 --max-chain-iter
  int        rmq_inner   = 1000;   // minimap2 --rmq-inner
  int        rmq_cap     = 100000;
  float      gap_scale   = 0.8f;   // minimap2 --chain-gap-scale
  int        seed_len    = 20;     // seed length: matches are tiled with seeds of this length (nucmer -l)
};

// Anchor: 0-based position in reference record rid, 0-based position on
// the query strand (as the MUMmer matches: reverse complemented
// coordinates for the reverse strand), and length.
struct anchor {
  int32_t rid;
  int64_t rpos, qpos, len;
};

// Chain the anchors (all of one query strand). Each chain is returned as a
// list of pieces of anchors, in increasing order of position: the portion
// [off, off + len) of the anchor is used (the beginning of an anchor may be
// clipped so that consecutive pieces do not overlap, and a chain may use
// only part of an anchor). Returns the chains in decreasing order of score.
struct chain_piece {
  size_t  anchor;
  int64_t off, len;
};
struct chain_t {
  int32_t                  rid;
  int64_t                  score;
  std::vector<chain_piece> pieces;
};
std::vector<chain_t> chain_anchors(const chain_options& o, const std::vector<anchor>& anchors);

} // namespace alt
} // namespace mummer

#endif // __MUMMER_ALT_ALIGNERS_HPP__

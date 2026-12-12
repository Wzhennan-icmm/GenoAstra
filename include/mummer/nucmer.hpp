#ifndef __NUCMER_H__
#define __NUCMER_H__

#include <vector>
#include <forward_list>
#include <thread>
#include <limits>
#include <memory>
#include <mutex>
#include <atomic>
#include <iostream>
#include <algorithm>
#include <functional>
#include <tuple>

#include <mummer/sparseSA.hpp>
#include <mummer/mgaps.hh>
#include <mummer/postnuc.hh>
#include <jellyfish/stream_manager.hpp>
#include <jellyfish/whole_sequence_parser.hpp>
#include <mt_skip_list/set.hpp>
#include <mummer/gpu/gpu_backend.hpp>
#include <mummer/alt_aligners.hpp>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace mummer {

// Limit number of threads to use
inline void set_num_threads(int nb) {
#ifdef _OPENMP
  omp_set_num_threads(nb);
#endif
}

inline int get_num_threads() {
#ifdef _OPENMP
  return omp_get_num_threads();
#else
  return 1;
#endif
}

namespace nucmer {
void reverse_complement(std::string& s);

enum match_type { MUM, MUMREFERENCE, MAXMATCH };
enum ori_type { FORWARD = 1, REVERSE = 2, BOTH = 3 };
struct Options {
  Options()
    : match(MUMREFERENCE)
    , min_len(20)
    , orientation(BOTH)
    , fixed_separation(5)
    , max_separation(90)
    , min_output_score(65)
    , separation_factor(0.12)
    , use_extent(false)
    , do_delta(true)
    , do_extend(true)
    , to_seqend(false)
    , do_shadows(false)
    , break_len(200)
    , banding(0)
  { }

  // Setters corresponding to nucmer.pl switches
  Options& mum() { match = MUM; return *this; }
  Options& mumcand() { return mumreference(); }
  Options& mumreference() { match = MUMREFERENCE; return *this; }
  Options& maxmatch() { match = MAXMATCH; return *this; }
  Options& breaklen(long l) { break_len = l; return *this; }
  Options& banded() { banding = 1; return *this; }
  Options& nobanded() { banding = 0; return *this; }
  Options& mincluster(long m) { min_output_score = m; return *this; }
  Options& diagdiff(long d) { fixed_separation = d; return *this; }
  Options& diagfactor(double f) { separation_factor = f; return *this; }
  Options& extend() { do_extend = true; return *this; }
  Options& noextend() { do_extend = false; return *this; }
  Options& forward() { orientation = FORWARD; return *this; }
  Options& maxgap(long m) { max_separation = m; return *this; }
  Options& minmatch(long m) { min_len = m; return *this; }
  Options& optimize() { to_seqend = false; return *this; }
  Options& nooptimize() { to_seqend = true; return *this; }
  Options& reverse() { orientation = REVERSE; return *this; }
  Options& simplify() { do_shadows = false; return *this; }
  Options& nosimplify() { do_shadows = true; return *this; }

  // Options for mummer
  match_type match;
  int        min_len;
  ori_type   orientation;

  // Options for mgaps
  long   fixed_separation;
  long   max_separation;
  long   min_output_score;
  double separation_factor;
  bool   use_extent;

  // Options for postnuc
  bool do_delta;
  bool do_extend;
  bool to_seqend;
  bool do_shadows;
  int  break_len;
  int  banding;

  // Collinearity (clustering / chaining) module: mgaps (default) or the
  // chaining of minimap2 / Winnowmap2
  alt::chain_options chain;
};

// FastaRecord information, pointing to an existing string. Meant to
// be used with postnuc code, which is 1 based. I.e., the first base
// is in m_seq[1]. m_seq[0] contains a separator (probably, don't
// count on it). The addressable part is [1, m_len].
class FastaRecordSeq {
  static const std::string empty_string;
  const char* m_seq;
  size_t      m_len;
  std::string m_Id;

public:
  FastaRecordSeq(const char* seq, const char* Id = "")
    : m_seq(seq)
    , m_len(strlen(seq))
    , m_Id(Id)
  { }
  FastaRecordSeq(const char* seq, long int len, const char* Id = "")
    : m_seq(seq)
    , m_len(len)
    , m_Id(Id)
  {
    assert(strlen(seq) == (size_t)len);
  }
  FastaRecordSeq(const std::string& seq, const char* Id = "")
    : FastaRecordSeq(seq.c_str(), seq.size(), Id)
  { }
  FastaRecordSeq(FastaRecordSeq&& rhs) = default;
  FastaRecordSeq& operator=(FastaRecordSeq&& rhs) = default;

  const std::string& Id() const { return m_Id; }
  long len() const { return m_len; }
  const char* seq() const { return m_seq - 1; }
};

///////////////////////////////////////////
// Align two sequences given as strings. //
///////////////////////////////////////////
class SequenceAligner {
  const mummer::sparseSA         sa;
  const mgaps::ClusterMatches    clusterer;
  const postnuc::merge_syntenys  merger;
  const FastaRecordSeq           Ref;
  const Options                  options;

public:
  SequenceAligner(const char* reference, size_t reference_len, const Options opts = Options())
    : sa(mummer::sparseSA::create_auto(reference, reference_len, opts.min_len, true))
    , clusterer(opts.fixed_separation, opts.max_separation,
                opts.min_output_score, opts.separation_factor,
                opts.use_extent)
    , merger(opts.do_delta, opts.do_extend, opts.to_seqend, opts.do_shadows,
             opts.break_len, opts.banding, sw_align::NUCLEOTIDE)
    , Ref(reference)
    , options(opts)
  { }
  explicit SequenceAligner(const std::string& reference, const Options opts = Options())
    : SequenceAligner(reference.c_str(), reference.length(), opts)
  { }

  // Align a single DNA sequence <query> against a single DNA sequence <reference>.
  void align(const char* query, size_t query_len, std::vector<postnuc::Alignment>& alignments);

  inline std::vector<postnuc::Alignment> align(const char* query, size_t query_len) {
    std::vector<postnuc::Alignment> alignments;
    align(query, query_len, alignments);
    return alignments;
  }
};

inline void align_sequences(const char* reference, size_t reference_len,
                            const char* query,  size_t query_len,
                            std::vector<postnuc::Alignment>& alignments,
                            const Options opts = Options()) {
  SequenceAligner aligner(reference, reference_len, opts);
  aligner.align(query, query_len, alignments);
}

inline std::vector<postnuc::Alignment> align_sequences(const char* reference, size_t reference_len,
                                                       const char* query,  size_t query_len,
                                                       const Options opts = Options()) {
  SequenceAligner aligner(reference, reference_len, opts);
  return aligner.align(query, query_len);
}
inline std::vector<postnuc::Alignment> align_sequences(const std::string& reference, const std::string& query, const Options opts = Options()) {
  return align_sequences(reference.c_str(), reference.size(), query.c_str(), query.size(), opts);
}


// Sequence concatenated and headers
class FastaRecordPtr;
struct sequence_info {
  struct record { size_t seq, header; };
  std::vector<record> records;
  std::string         sequence;
  std::string         headers;

  static std::unique_ptr<std::ifstream> open_path(const char* path);

  // Load from a file
  sequence_info(std::istream& is, size_t chunk_size);
  explicit sequence_info(std::istream& is) : sequence_info(is, std::numeric_limits<size_t>::max()) { }
  sequence_info(std::unique_ptr<std::ifstream>&& is, size_t chunk_size) : sequence_info(*is, chunk_size) { }
  explicit sequence_info(const char* path) : sequence_info(open_path(path), std::numeric_limits<size_t>::max()) { }
  sequence_info(sequence_info&& rhs) = default;
  sequence_info(const sequence_info& rhs) = delete;
  sequence_info& operator=(const sequence_info& rhs) = delete;
  // Return the FastaRecordPtr corresponding to the sequence containing position pos
  FastaRecordPtr find(size_t pos) const;

  size_t size() const { return records.size() - 1; }
  const char* seq(size_t i) const { return sequence.data() + records[i].seq; }
  size_t seq_size(size_t i) const { return records[i+1].seq - records[i].seq - 1; }
  const char*  header(size_t i) const { return headers.data() + records[i].header; }
};

class FastaRecordPtr {
  const sequence_info& m_info;
  const size_t         m_id;
public:
  FastaRecordPtr(const sequence_info& info, size_t id)
    : m_info(info), m_id(id)
  { assert(m_id < m_info.records.size()); }

  long len() const {
    assert(m_id < m_info.records.size());
    return m_info.records[m_id + 1].seq - m_info.records[m_id].seq - 1;
  }
  const char* seq() const {
    assert(m_id < m_info.records.size());
    return m_info.sequence.c_str() + m_info.records[m_id].seq - 1;
  }
  size_t seq_offset() const {
    assert(m_id < m_info.records.size());
    return m_info.records[m_id].seq;
  }
  const char* Id() const {
    assert(m_id < m_info.records.size());
    return m_info.headers.c_str() + m_info.records[m_id].header;
  }
  bool operator==(const FastaRecordPtr& rhs) const { return m_id == rhs.m_id; }
  bool operator<(const FastaRecordPtr& rhs) const { return m_id < rhs.m_id; }
};


// //////////////////////////////////////////////////////////////////////////////
// // Align many sequences given as sequence files (in fasta or fastq format). //
// //////////////////////////////////////////////////////////////////////////////
// Timing of each query sequence (nucmer --profile): where the time of a run goes, which sequence ends it
struct record_profile {
  uint64_t    index = 0;          // order in the query file(s), from 0
  int         thread = 0;
  std::string name;
  int64_t     length = 0;
  double      t_start = 0, t_end = 0;            // seconds since the start of the run
  double      match_fwd = 0, cluster_fwd = 0, match_rev = 0, cluster_rev = 0;
  double      upload = 0, speculate = 0, extend = 0;
  uint64_t    matches_fwd = 0, matches_rev = 0, alignments = 0;
  gpu::thread_counters       gpu;                 // counters of the back end over this sequence
  sw_align::cpu_dp_counters  cpu_dp;              // CPU alignment engine over this sequence
};

class record_profiler {
  std::mutex                  m_mtx;
  std::vector<record_profile> m_recs;
  std::atomic<int>            m_threads{0};
public:
  void add(record_profile&& r) {
    std::lock_guard<std::mutex> lk(m_mtx);
    m_recs.push_back(std::move(r));
  }
  int thread_id() {
    static thread_local int id = -1;
    if(id < 0) id = m_threads++;
    return id;
  }
  std::vector<record_profile> records() {
    std::lock_guard<std::mutex> lk(m_mtx);
    std::vector<record_profile> r = m_recs;
    std::sort(r.begin(), r.end(), [](const record_profile& a, const record_profile& b) { return a.index < b.index; });
    return r;
  }
};
// The profiler of the run (nullptr: no timing)
inline record_profiler*& the_record_profiler() {
  static record_profiler* p = nullptr;
  return p;
}

// Called after each query sequence, with its index in the input: all its alignments have been given to the output
struct no_record_done {
  void operator()(uint64_t) const { }
};

class FileAligner {
  const sequence_info           m_reference_info;
  const mummer::sparseSA        m_sa;
  const mgaps::ClusterMatches   m_clusterer;
  //  const postnuc::merge_syntenys merger;
  const Options                 m_options;
  gpu::backend*                 m_gpu = nullptr; // optional GPU acceleration

  // Group the matches A[1..N] (one strand of a query) into clusters with the
  // selected collinearity module, call out(cluster) for each cluster.
  template<typename Output>
  void cluster_matches(std::vector<mgaps::Match_t>& matches, mgaps::UnionFind& UF, Output out, bool long_mode, long qlen) const {
    if(m_options.chain.type != alt::CHAIN_MGAPS) {
      try {
        chain_matches(matches, out, qlen);
        return;
      } catch(std::exception& e) {
        static std::atomic<int> warned(0);
        if(warned++ == 0)
          std::cerr << "Warning: chaining failed (" << e.what() << "), using mgaps\n";
      }
    }
    if(long_mode)
      m_clusterer.Cluster_each_long(matches.data(), matches.size() - 1, out);
    else
      m_clusterer.Cluster_each(matches.data(), UF, matches.size() - 1, out);
  }

  // Chaining of the matches with minimap2 / Winnowmap2 (alt::chain_anchors)
  template<typename Output>
  void chain_matches(std::vector<mgaps::Match_t>& matches, Output out, long qlen) const {
    const auto& recs = m_reference_info.records;
    std::vector<alt::anchor> anchors;
    anchors.reserve(matches.size());
    for(size_t i = 1; i < matches.size(); ++i) {
      const auto& m = matches[i];
      auto it = std::upper_bound(recs.cbegin(), recs.cend(), (size_t)m.Start1,
                                 [](size_t pos, const sequence_info::record& r) { return pos < r.seq; });
      const int32_t rid = it - recs.cbegin() - 1;
      anchors.push_back({ rid, (int64_t)(m.Start1 - recs[rid].seq - 1), (int64_t)(m.Start2 - 1), (int64_t)m.Len });
    }
    alt::chain_options copt = m_options.chain;
    copt.qlen = qlen;
    const auto chains = alt::chain_anchors(copt, anchors);
    mgaps::cluster_type cl;
    for(const auto& ch : chains) {
      cl.clear();
      for(const auto& p : ch.pieces) {
        const auto& m = matches[p.anchor + 1];
        mgaps::Match_t x(m.Start1 + p.off, m.Start2 + p.off, p.len);
        x.Simple_Score = p.len;
        x.Simple_From  = -1;
        x.Simple_Adj   = 0; // pieces do not overlap
        x.cluster_id   = 0;
        cl.push_back(x);
      }
      out(cl);
    }
  }

  // With the chaining modules, two chains of the same region may be
  // extended into the same alignment: remove exact duplicates.
  template<typename AlignmentOut>
  std::function<void(std::vector<postnuc::Alignment>&&, const FastaRecordPtr&, const FastaRecordSeq&)>
  dedup_alignments(AlignmentOut& out) const {
    const bool active = m_options.chain.type != alt::CHAIN_MGAPS;
    return [&out, active](std::vector<postnuc::Alignment>&& als, const FastaRecordPtr& Af, const FastaRecordSeq& Bf) {
      if(active && als.size() > 1) {
        std::vector<size_t> idx(als.size());
        for(size_t i = 0; i < idx.size(); ++i) idx[i] = i;
        auto key = [&](size_t i) { const auto& a = als[i]; return std::make_tuple(a.sA, a.eA, a.sB, a.eB, a.dirB); };
        std::stable_sort(idx.begin(), idx.end(), [&](size_t i, size_t j) { return key(i) < key(j); });
        std::vector<bool> drop(als.size(), false);
        for(size_t k = 1; k < idx.size(); ++k)
          if(key(idx[k]) == key(idx[k - 1]) && als[idx[k]].delta == als[idx[k - 1]].delta)
            drop[idx[k]] = true;
        size_t w = 0;
        for(size_t i = 0; i < als.size(); ++i)
          if(!drop[i]) { if(w != i) als[w] = std::move(als[i]); ++w; }
        als.resize(w);
      }
      out(std::move(als), Af, Bf);
    };
  }

  // Find the anchor matches of query P, on the GPU if available.
  template<typename Output>
  void find_matches(const char* P, size_t Plen, Output out) const {
    if(m_gpu && m_gpu->opts().match) {
      std::vector<mummer::match_t> ms;
      m_gpu->find_matches(P, Plen, m_options.min_len, (gpu::match_kind)m_options.match, ms);
      for(const auto& m : ms) out(m);
      return;
    }
    switch(m_options.match) {
    case MUM: m_sa.findMUM_each(P, Plen, m_options.min_len, false, out); break;
    case MUMREFERENCE: m_sa.findMAM_each(P, Plen, m_options.min_len, false, out); break;
    case MAXMATCH: m_sa.findMEM_each(P, Plen, m_options.min_len, false, out); break;
    }
  }

public:
  FileAligner(const char* reference_path, Options opts = Options())
    : m_reference_info(reference_path)
    , m_sa(mummer::sparseSA::create_auto(m_reference_info.sequence.c_str(), m_reference_info.sequence.length(),
                                         opts.min_len, true))
    , m_clusterer(opts.fixed_separation, opts.max_separation,
                  opts.min_output_score, opts.separation_factor,
                  opts.use_extent)
    , m_options(opts)
  { }
  FileAligner(std::istream& is, size_t chunk_size, Options opts = Options())
    : m_reference_info(is, chunk_size)
    , m_sa(mummer::sparseSA::create_auto(m_reference_info.sequence.c_str(), m_reference_info.sequence.length(),
                                         opts.min_len, true))
    , m_clusterer(opts.fixed_separation, opts.max_separation,
                  opts.min_output_score, opts.separation_factor,
                  opts.use_extent)
    , m_options(opts)
  { }
  FileAligner(std::istream& is, Options opts = Options())
    : FileAligner(is, std::numeric_limits<size_t>::max(), opts)
  { }
  FileAligner(sequence_info&& reference_info, mummer::sparseSA&& sa, Options opts = Options())
    : m_reference_info(std::move(reference_info))
    , m_sa(std::move(sa))
    , m_clusterer(opts.fixed_separation, opts.max_separation,
                  opts.min_output_score, opts.separation_factor,
                  opts.use_extent)
    , m_options(opts)
  { }

  const mummer::sparseSA& sa() const { return m_sa; }
  const sequence_info& reference_info() const { return m_reference_info; }
  const Options& options() const { return m_options; }

  // Use the GPU back end (nullptr: CPU only). The back end must have been
  // created on the suffix array and reference of this aligner.
  void set_gpu(gpu::backend* g) { m_gpu = g; }
  gpu::backend* get_gpu() const { return m_gpu; }

  // TODO: remove code duplication with thread_align_file
  // Align the sequence query against the references
  // template<typename AlignmentOut>
  // void align(const char* query, size_t query_len, AlignmentOut alignments) const;
  // template<typename AlignmentOut>
  // void align(const std::string& query, AlignmentOut alignments) const {
  //   align(query.c_str(), query.length(), alignments);
  // }

  // Aligne the sequences in the file query against the references, in
  // parallel
  template<typename AlignmentOut>
  void align_file(const char* query_path, AlignmentOut alignments, unsigned int threads = std::thread::hardware_concurrency()) const;

  template<typename Parser, typename AlignmentOut>
  static void trampoline_align_file(const FileAligner* self, Parser* parser, AlignmentOut alignments) {
    self->thread_align_file(*parser, alignments);
  }
  template<typename Parser, typename AlignmentOut, typename RecordDone = no_record_done>
  void thread_align_file(Parser& parser, AlignmentOut alignments, RecordDone record_done = RecordDone()) const;

  template<typename AlignmentOut>
  void align_long_sequences(const FastaRecordSeq& query, AlignmentOut alignments) const;
};

//
// Implementation of templated methods
//
// Need to merge align with thread_align_file. Too much code duplication.
// template<typename AlignmentOut>
// void FileAligner::align(const char* query, size_t query_len, AlignmentOut alignments) const {
//   typedef postnuc::Synteny<FastaRecordPtr> synteny_type;
//   std::vector<mgaps::Match_t>       fwd_matches(1), bwd_matches(1);
//   FastaRecordSeq                    Query(query, query_len);
//   std::vector<synteny_type>         syntenys;
//   std::forward_list<FastaRecordPtr> records;
//   mgaps::UnionFind                  UF;
//   char                              cluster_dir;
//   const postnuc::merge_syntenys     merger(m_options.do_delta, m_options.do_extend,
//                                            m_options.to_seqend, m_options.do_shadows,
//                                            m_options.break_len, m_options.banding,
//                                            sw_align::NUCLEOTIDE);

//   auto append_cluster = [&](const mgaps::cluster_type& cluster) {
//     postnuc::Cluster cl(cluster_dir);
//     // Re-map the reference coordinate back to its original sequence
//     const auto record  = m_reference_info.find(cluster[0].Start1);
//     const long offset  = record.seq_offset() + 1;
//     auto       synteny = syntenys.rbegin();
//     auto       it      = records.cbegin();
//     for( ; it != records.cend(); ++it, ++synteny)
//       if(*it == record)
//         break;
//     if(it == records.cend()) {
//       assert(synteny == syntenys.rend());
//       records.push_front(record);
//       syntenys.push_back(synteny_type(&records.front()));
//       synteny = syntenys.rbegin();
//     }

//     cl.matches.push_back({ cluster[0].Start1 - offset, cluster[0].Start2, cluster[0].Len });
//     for(size_t i = 1; i < cluster.size(); ++i) {
//       const auto& m = cluster[i];
//       cl.matches.push_back({ m.Start1 + m.Simple_Adj - offset, m.Start2 + m.Simple_Adj, m.Len - m.Simple_Adj });
//       assert(cl.matches.back().sA >= 1 && cl.matches.back().sA + cl.matches.back().len <= record.len());
//       assert(cl.matches.back().sB >= 1 && cl.matches.back().sB + cl.matches.back().len <= Query.len());
//     }
//     synteny->clusters.push_back(std::move(cl));
//   };

//   assert(fwd_matches.size() == 1);
//   assert(bwd_matches.size() == 1);
//   if(m_options.orientation & FORWARD) {
//     auto append_matches = [&](const mummer::match_t& m) { fwd_matches.push_back({ m.ref + 1, m.query + 1, m.len }); };
//     switch(m_options.match) {
//     case MUM: m_sa.findMUM_each(query, query_len, m_options.min_len, false, append_matches); break;
//     case MUMREFERENCE: m_sa.findMAM_each(query, query_len, m_options.min_len, false, append_matches); break;
//     case MAXMATCH: m_sa.findMEM_each(query, query_len, m_options.min_len, false, append_matches); break;
//     }
//     cluster_dir = postnuc::FORWARD_CHAR;
//     m_clusterer.Cluster_each(fwd_matches.data(), UF, fwd_matches.size() - 1, append_cluster);
//   }

//   if(m_options.orientation & REVERSE) {
//     std::string rquery(query, query_len);
//     reverse_complement(rquery);
//     auto append_matches = [&](const mummer::match_t& m) { bwd_matches.push_back({ m.ref + 1, m.query + 1, m.len }); };
//     switch(m_options.match) {
//     case MUM: m_sa.findMUM_each(rquery, m_options.min_len, false, append_matches); break;
//     case MUMREFERENCE: m_sa.findMAM_each(rquery, m_options.min_len, false, append_matches); break;
//     case MAXMATCH: m_sa.findMEM_each(rquery, m_options.min_len, false, append_matches); break;
//     }
//     cluster_dir = postnuc::REVERSE_CHAR;
//     m_clusterer.Cluster_each(bwd_matches.data(), UF, bwd_matches.size() - 1, append_cluster);
//   }

//   merger.processSyntenys_each(syntenys, Query, dedup_alignments(alignments));
// }

template<typename AlignmentOut>
void FileAligner::align_file(const char* query_path, AlignmentOut alignments, unsigned int nb_threads) const {
  typedef jellyfish::stream_manager<const char**>          stream_manager;
  typedef jellyfish::whole_sequence_parser<stream_manager> sequence_parser;
  stream_manager  streams(&query_path, &query_path + 1);
  sequence_parser parser(4 * nb_threads, 10, 1, streams);

  std::vector<std::thread> threads;
  for(unsigned int i = 0; i < nb_threads; ++i) {
    threads.push_back(std::thread(trampoline_align_file<AlignmentOut>, this, &parser, alignments));
  }
  for(auto& th : threads)
    th.join();
}

template<typename Parser, typename AlignmentOut, typename RecordDone>
void FileAligner::thread_align_file(Parser& parser, AlignmentOut alignments, RecordDone record_done) const {
  typedef postnuc::Synteny<FastaRecordPtr> synteny_type;
  std::vector<mgaps::Match_t>       fwd_matches(1), bwd_matches(1);
  std::vector<synteny_type>         syntenys;
  std::forward_list<FastaRecordPtr> records;
  FastaRecordSeq                    Query("");
  mgaps::UnionFind                  UF;
  char                              cluster_dir;
  const postnuc::merge_syntenys     merger(m_options.do_delta, m_options.do_extend,
                                           m_options.to_seqend, m_options.do_shadows,
                                           m_options.break_len, m_options.banding,
                                           sw_align::NUCLEOTIDE);

  auto append_cluster = [&](const mgaps::cluster_type& cluster) {
    for(size_t i = 0; i < cluster.size(); ) { // i increment in inner loop
      postnuc::Cluster cl(cluster_dir);
      // Re-map the reference coordinate back to its original sequence
      const auto record  = m_reference_info.find(cluster[i].Start1);
      const long offset  = record.seq_offset();
      const long end     = offset + record.len();

      auto       synteny = syntenys.rbegin();
      auto       it      = records.cbegin();
      for( ; it != records.cend(); ++it, ++synteny)
        if(*it == record)
          break;
      if(it == records.cend()) {
        assert(synteny == syntenys.rend());
        records.push_front(record);
        syntenys.push_back(synteny_type(&records.front()));
        synteny = syntenys.rbegin();
      }

      for( ; i < cluster.size(); ++i) { // Add matches to current cluster until find a different reference
        const auto& m   = cluster[i];
        const long  sA  = m.Start1 + m.Simple_Adj;
        if(sA <= offset || sA > end) // Match to a different reference
          break;
        cl.matches.push_back({ sA - offset, m.Start2 + m.Simple_Adj, m.Len - m.Simple_Adj });
        assert(cl.matches.back().sA >= 1 && cl.matches.back().sA + cl.matches.back().len - 1 <= record.len());
        assert(cl.matches.back().sB >= 1 && cl.matches.back().sB + cl.matches.back().len - 1 <= Query.len());
      }
      synteny->clusters.push_back(std::move(cl));
    }
  };

  record_profiler* const prof = the_record_profiler();
  auto clock = [prof]() { return prof ? gpu::clock_s() : 0.0; };
  while(true) {
    typename Parser::job j(parser);
    if(j.is_empty()) break;

    for(size_t i = 0; i < j->nb_filled; ++i) {
      for(char& c : j->data[i].seq)
        c = std::tolower(c);
      size_t space = j->data[i].header.find_first_of(" \t");
      if(space != std::string::npos)
        j->data[i].header[space] = '\0';
      Query = FastaRecordSeq(j->data[i].seq.c_str(), j->data[i].seq.length(), j->data[i].header.c_str());
      record_profile rp;
      gpu::thread_counters      gc0;
      sw_align::cpu_dp_counters cc0;
      if(prof) {
        rp.index   = j->first_index + i;
        rp.thread  = prof->thread_id();
        rp.name    = j->data[i].header.c_str();
        rp.length  = Query.len();
        rp.t_start = clock();
        gc0 = gpu::this_thread_counters();
        cc0 = sw_align::this_thread_cpu_dp();
      }
      fwd_matches.resize(1);
      bwd_matches.resize(1);
      syntenys.clear();
      records.clear();
      assert(fwd_matches.size() == 1);
      assert(bwd_matches.size() == 1);
      assert(syntenys.empty());
      if(m_options.orientation & FORWARD) {
        auto append_matches = [&](const mummer::match_t& m) { fwd_matches.push_back({ m.ref + 1, m.query + 1, m.len }); };
        const double t0 = clock();
        find_matches(Query.seq() + 1, Query.len(), append_matches);
        const double t1 = clock();
        rp.matches_fwd = fwd_matches.size() - 1;
        cluster_dir = postnuc::FORWARD_CHAR;
        cluster_matches(fwd_matches, UF, append_cluster, false, Query.len());
        rp.match_fwd = t1 - t0;
        rp.cluster_fwd = clock() - t1;
      }

      if(m_options.orientation & REVERSE) {
        const double t0 = clock();
        std::string rquery(Query.seq() + 1, Query.len());
        reverse_complement(rquery);
        auto append_matches = [&](const mummer::match_t& m) {
          bwd_matches.push_back({ m.ref + 1, m.query + 1, m.len });
        };
        find_matches(rquery.c_str(), rquery.size(), append_matches);
        const double t1 = clock();
        rp.matches_rev = bwd_matches.size() - 1;
        cluster_dir = postnuc::REVERSE_CHAR;
        cluster_matches(bwd_matches, UF, append_cluster, false, Query.len());
        rp.match_rev = t1 - t0;
        rp.cluster_rev = clock() - t1;
      }
      // Count the alignments given to the output (profile only)
      auto counting = [&](std::vector<postnuc::Alignment>&& als, const FastaRecordPtr& Af, const FastaRecordSeq& Bf) {
        rp.alignments += als.size();
        alignments(std::move(als), Af, Bf);
      };
      if(m_gpu && m_gpu->opts().extend) {
        const double t0 = clock();
        m_gpu->begin_query(Query.seq(), Query.len());
        const double t1 = clock();
        m_gpu->speculate(syntenys, merger);
        const double t2 = clock();
        if(prof) merger.processSyntenys_each(syntenys, Query, dedup_alignments(counting));
        else     merger.processSyntenys_each(syntenys, Query, dedup_alignments(alignments));
        const double t3 = clock();
        m_gpu->end_query();
        rp.upload = (t1 - t0) + (clock() - t3);
        rp.speculate = t2 - t1;
        rp.extend = t3 - t2;
      } else {
        const double t0 = clock();
        if(prof) merger.processSyntenys_each(syntenys, Query, dedup_alignments(counting));
        else     merger.processSyntenys_each(syntenys, Query, dedup_alignments(alignments));
        rp.extend = clock() - t0;
      }
      record_done(j->first_index + i);
      if(prof) {
        rp.t_end = clock();
        const gpu::thread_counters& g1 = gpu::this_thread_counters();
        rp.gpu.gpu_jobs     = g1.gpu_jobs - gc0.gpu_jobs;
        rp.gpu.gpu_wait_ns  = g1.gpu_wait_ns - gc0.gpu_wait_ns;
        rp.gpu.route_cpu    = g1.route_cpu - gc0.route_cpu;
        rp.gpu.route_cpu_ns = g1.route_cpu_ns - gc0.route_cpu_ns;
        rp.gpu.spec_jobs    = g1.spec_jobs - gc0.spec_jobs;
        rp.gpu.spec_wait_ns = g1.spec_wait_ns - gc0.spec_wait_ns;
        rp.gpu.spec_hits    = g1.spec_hits - gc0.spec_hits;
        rp.gpu.small_cpu    = g1.small_cpu - gc0.small_cpu;
        rp.gpu.match_ns     = g1.match_ns - gc0.match_ns;
        rp.gpu.replay_ns    = g1.replay_ns - gc0.replay_ns;
        const sw_align::cpu_dp_counters& c1 = sw_align::this_thread_cpu_dp();
        rp.cpu_dp.calls = c1.calls - cc0.calls;
        rp.cpu_dp.ns    = c1.ns - cc0.ns;
        prof->add(std::move(rp));
      }
    }
  }

}

template<typename AlignmentOut>
void FileAligner::align_long_sequences(const FastaRecordSeq& query, AlignmentOut alignments) const {
  typedef postnuc::Synteny<FastaRecordPtr>  synteny_type;
  typedef mt_skip_list::set<FastaRecordPtr> record_container;
  typedef mt_skip_list::set<synteny_type>   synteny_container;

  std::vector<mgaps::Match_t>       fwd_matches(1), bwd_matches(1);
  record_container                  records;
  synteny_container                 syntenys;
  char                              cluster_dir;
  const postnuc::merge_syntenys     merger(m_options.do_delta, m_options.do_extend,
                                           m_options.to_seqend, m_options.do_shadows,
                                           m_options.break_len, m_options.banding,
                                           sw_align::NUCLEOTIDE);
  std::mutex                        clusters_mtx;
  mgaps::UnionFind                  dummy_UF; // not used in long mode

  // append_cluster maybe called by multiple threads at once
  auto append_cluster = [&](const mgaps::cluster_type& cluster) {
    for(size_t i = 0; i < cluster.size(); ) { // i increment in inner loop
      postnuc::Cluster cl(cluster_dir);
      // Re-map the reference coordinate back to its original sequence
      const auto record  = m_reference_info.find(cluster[i].Start1);
      const long offset  = record.seq_offset();
      const long end     = offset + record.len();

      // Iterator to newly inserted or existing synteny object for that record
      auto record_it = records.insert(std::move(record));
      auto synteny = syntenys.emplace(&*record_it.first).first;

      for( ; i < cluster.size(); ++i) { // Add matches to current cluster until find a different reference
        const auto& m   = cluster[i];
        const long  sA  = m.Start1 + m.Simple_Adj;
        if(sA <= offset || sA > end) // Match to a different reference
          break;
        cl.matches.push_back({ sA - offset, m.Start2 + m.Simple_Adj, m.Len - m.Simple_Adj });
        assert(cl.matches.back().sA >= 1 && cl.matches.back().sA + cl.matches.back().len - 1 <= record.len());
        assert(cl.matches.back().sB >= 1 && cl.matches.back().sB + cl.matches.back().len - 1 <= query.len());
      }
      { std::lock_guard<std::mutex> lck(clusters_mtx);
        synteny->clusters.push_back(std::move(cl));
      }
    }
  };

  fwd_matches.resize(1);
  bwd_matches.resize(1);
  syntenys.clear();
  records.clear();

  if(m_options.orientation & FORWARD) {
    auto append_matches = [&](const mummer::match_t& m) { fwd_matches.push_back({ m.ref + 1, m.query + 1, m.len }); };
    find_matches(query.seq() + 1, query.len(), append_matches);
    cluster_dir = postnuc::FORWARD_CHAR;
    cluster_matches(fwd_matches, dummy_UF, append_cluster, true, query.len());
  }

  if(m_options.orientation & REVERSE) {
    std::string rquery(query.seq() + 1, query.len());
    reverse_complement(rquery);
    auto append_matches = [&](const mummer::match_t& m) {
      bwd_matches.push_back({ m.ref + 1, m.query + 1, m.len });
    };
    find_matches(rquery.c_str(), rquery.size(), append_matches);
    cluster_dir = postnuc::REVERSE_CHAR;
    cluster_matches(bwd_matches, dummy_UF, append_cluster, true, query.len());
  }
  if(m_gpu && m_gpu->opts().extend) {
    m_gpu->begin_query(query.seq(), query.len());
    m_gpu->speculate(syntenys, merger);
    merger.processSyntenys_long_each(syntenys, query, dedup_alignments(alignments));
    m_gpu->end_query();
  } else {
    merger.processSyntenys_long_each(syntenys, query, dedup_alignments(alignments));
  }
}

} // namespace nucmer
} // namespace mummer

#endif /* __NUCMER_H__ */

// Engine independent part of the alternative aligners: conversion of the
// minimap2 / Winnowmap2 / LASTZ alignments to MUMmer alignments (delta
// encoding, error statistics) and output. Always compiled (LASTZ is
// available even without the minimap2 / Winnowmap2 modules).

#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>

#include <mummer/alt_aligners.hpp>
#include <mummer/postnuc.hh>
#include <mummer/nucmer.hpp>
#include "gz_compat.hpp"
#include "../../third_party/minimap2/kseq.h"

KSEQ_INIT(gzFile, gzread)

namespace mummer {
namespace alt {

namespace {

struct fasta_seq {
  std::string name;
  std::string seq; // seq[0] is a padding '\0': seq[1] is the first base
  int64_t len() const { return (int64_t)seq.size() - 1; }
  const char* seq1() const { return seq.c_str(); }       // 1-based
  const char* seq0() const { return seq.c_str() + 1; }   // 0-based
};

std::vector<fasta_seq> load_fasta(const std::string& path) {
  gzFile fp = path == "-" ? gzdopen(0, "r") : gzopen(path.c_str(), "r");
  if(!fp) throw std::runtime_error("can't open '" + path + "'");
  kseq_t* ks = kseq_init(fp);
  std::vector<fasta_seq> res;
  int l;
  while((l = kseq_read(ks)) >= 0) {
    res.emplace_back();
    res.back().name = ks->name.s;
    res.back().seq.reserve(ks->seq.l + 1);
    res.back().seq.push_back('\0');
    res.back().seq.append(ks->seq.s, ks->seq.l);
  }
  kseq_destroy(ks);
  gzclose(fp);
  if(l < -1) throw std::runtime_error("error while reading '" + path + "'");
  return res;
}

// Convert an engine alignment to a MUMmer alignment
postnuc::Alignment to_alignment(const hit& h, int64_t qlen) {
  postnuc::Alignment A;
  A.dirB = h.rev ? postnuc::REVERSE_CHAR : postnuc::FORWARD_CHAR;
  A.sA = h.rs + 1;
  A.eA = h.re;
  if(!h.rev) {
    A.sB = h.qs + 1;
    A.eB = h.qe;
  } else { // coordinates on the reverse complement of the query
    A.sB = qlen - h.qe + 1;
    A.eB = qlen - h.qs;
  }
  A.deltaApos = 0;
  A.Errors = A.SimErrors = A.NonAlphas = 0;
  // Delta: positive = base of the reference aligned to a gap (CIGAR D),
  // negative = base of the query aligned to a gap (CIGAR I). Each value is
  // the distance from the previous indel.
  long    count = 1;
  int64_t ra = 0, qa = 0;
  for(uint32_t c : h.cigar) {
    const uint32_t op = c & 0xf, len = c >> 4;
    switch(op) {
    case 0: case 7: case 8: // M = X
      count += len; ra += len; qa += len;
      break;
    case 2: case 3: // D N
      A.delta.push_back(count);
      for(uint32_t i = 1; i < len; ++i) A.delta.push_back(1);
      count = 1; ra += len;
      break;
    case 1: // I
      A.delta.push_back(-count);
      for(uint32_t i = 1; i < len; ++i) A.delta.push_back(-1);
      count = 1; qa += len;
      break;
    default: // S H P: not expected in the middle of an alignment
      break;
    }
  }
  if(ra != h.re - h.rs || qa != h.qe - h.qs) {
    std::ostringstream os;
    os << "inconsistent CIGAR (ref " << ra << " vs " << (h.re - h.rs) << ", query " << qa << " vs " << (h.qe - h.qs) << ")";
    throw std::runtime_error(os.str());
  }
  for(long d : A.delta) A.deltaApos += std::abs(d) - (d < 0 ? 1 : 0);
  return A;
}

} // namespace

int align_files(const options& opts, const std::string& ref_file, const std::string& qry_file, output& out) {
  // Reference sequences, for the error statistics and the SAM output
  if(opts.verbose) std::cerr << "nucmer: reading reference '" << ref_file << "'\n";
  std::vector<fasta_seq> refs = load_fasta(ref_file);
  if(refs.empty()) throw std::runtime_error("no sequence in reference '" + ref_file + "'");
  if(out.on_refs) {
    std::vector<std::pair<std::string, int64_t>> names;
    for(const auto& r : refs) names.push_back({ r.name, r.len() });
    out.on_refs(names);
  }

  engine_options eo;
  eo.preset   = opts.preset;
  eo.threads  = opts.threads;
  eo.want_paf = out.paf != nullptr;
  eo.extra    = opts.extra;
  eo.verbose  = opts.verbose;
  eo.tmpdir   = opts.tmpdir;
  eo.keep_tmp = opts.keep_tmp;
  if(opts.primary_only && opts.engine != LASTZ) eo.extra += " --secondary=no";
  if(opts.engine != LASTZ && !available())
    throw std::runtime_error("nucmer was compiled without the minimap2 / Winnowmap2 modules");

  std::vector<uint64_t> kmers;
  if(opts.engine == WINNOWMAP2) {
    if(!opts.wm_kmers_file.empty()) {
      eo.wm_kmers_file = opts.wm_kmers_file;
    } else {
      int k = wm2_preset_k(opts.preset);
      { // -k in the extra options
        std::istringstream is(opts.extra);
        std::string tok;
        while(is >> tok) if(tok == "-k" && (is >> tok)) k = atoi(tok.c_str());
      }
      std::vector<const std::string*> seqs;
      for(const auto& r : refs) seqs.push_back(&r.seq);
      uint64_t T = 0, D = 0;
      kmers = repetitive_kmers(seqs, k, opts.wm_kmer_frac, opts.threads, opts.kmer_mem, &T, &D);
      if(opts.verbose)
        std::cerr << "nucmer: Winnowmap2 repetitive " << k << "-mers: " << kmers.size() << " of " << D
                  << " distinct (count > " << T << ", distinct=" << opts.wm_kmer_frac << ")\n";
      eo.wm_kmers = &kmers;
    }
  }

  const postnuc::merge_syntenys merger(true, true, false, false, 200, 0, sw_align::NUCLEOTIDE);

  auto on_index = [&](const std::vector<ref_seq>& irefs) {
    if(irefs.size() != refs.size())
      throw std::runtime_error("reference sequences differ between the index and the FASTA file");
    for(size_t i = 0; i < refs.size(); ++i)
      if(irefs[i].name != refs[i].name || irefs[i].len != refs[i].len())
        throw std::runtime_error("reference sequence '" + refs[i].name + "' differs between the index and the FASTA file");
  };

  size_t nq = 0, nal = 0;
  auto on_batch = [&](std::vector<query_result>& res) {
    for(auto& q : res) {
      ++nq;
      const int64_t qlen = q.seq.size();
      std::string   qpad;
      qpad.reserve(qlen + 1);
      qpad.push_back('\0');
      qpad += q.seq;
      std::map<int32_t, std::vector<postnuc::Alignment>> by_ref;
      for(const auto& h : q.hits) {
        if(h.cigar.empty()) continue;
        by_ref[h.rid].push_back(to_alignment(h, qlen));
      }
      for(auto& kv : by_ref) {
        const fasta_seq& R = refs[kv.first];
        auto& als = kv.second;
        std::sort(als.begin(), als.end(), [](const postnuc::Alignment& a, const postnuc::Alignment& b) {
            return a.sA < b.sA || (a.sA == b.sA && (a.sB < b.sB || (a.sB == b.sB && a.dirB < b.dirB)));
          });
        merger.computeErrors(als, R.seq1(), qpad.c_str(), qlen);
        nal += als.size();
        if(out.delta)
          postnuc::printDeltaAlignments(als, R.name, R.len(), q.name, qlen, *out.delta, opts.min_len);
        if(out.sam) {
          const nucmer::FastaRecordSeq A(R.seq0(), R.len(), R.name.c_str());
          const nucmer::FastaRecordSeq B(qpad.c_str() + 1, qlen, q.name.c_str());
          postnuc::printSAMAlignments(als, A, B, *out.sam, out.sam_long, opts.min_len);
        }
      }
      if(out.paf) *out.paf << q.paf;
    }
  };

  if(opts.verbose) {
    std::cerr << "nucmer: aligning with ";
    switch(opts.engine) {
    case MINIMAP2:   std::cerr << "minimap2 " << mm2_version(); break;
    case WINNOWMAP2: std::cerr << "Winnowmap " << wm2_version(); break;
    case LASTZ:      std::cerr << "LASTZ " << lastz_version(); break;
    }
    std::cerr << ", preset " << opts.preset << ", " << opts.threads << " thread" << (opts.threads > 1 ? "s" : "") << "\n";
  }
  int r = 1;
  switch(opts.engine) {
  case MINIMAP2:   r = mm2_run(eo, ref_file.c_str(), qry_file.c_str(), on_index, on_batch); break;
  case WINNOWMAP2: r = wm2_run(eo, ref_file.c_str(), qry_file.c_str(), on_index, on_batch); break;
  case LASTZ:      r = lz_run(eo, ref_file.c_str(), qry_file.c_str(), on_index, on_batch); break;
  }
  if(opts.verbose)
    std::cerr << "nucmer: " << nq << " query sequences, " << nal << " alignments\n";
  return r;
}

} // namespace alt
} // namespace mummer

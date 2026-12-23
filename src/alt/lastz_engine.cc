// LASTZ engine for nucmer --aligner lastz.
//
// The reference (LASTZ target) and the query are split at sequence
// boundaries and aligned by parallel LASTZ worker processes (see
// lastz_parallel.hpp). The chunk files use tokens as sequence names
// (T<index>, Q<index>), so that the alignments are mapped back to the
// sequences whatever their FASTA headers. The LASTZ alignments are read in
// the "general" format (with the CIGAR string with =/X operations) and
// handed to nucmer in the order of a single LASTZ run.

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>

#include <mummer/alt_aligners.hpp>
#include <mummer/lastz_parallel.hpp>

namespace mummer {
namespace alt {

bool lastz_available(std::string* path, std::string* tried) {
  const std::string exe = lastz::find_executable(tried);
  if(path) *path = exe;
  return !exe.empty();
}

std::string lastz_version() {
  const std::string exe = lastz::find_executable();
  if(exe.empty()) return "not available";
  const std::string v = lastz::executable_version(exe);
  const size_t      p = v.find("version ");
  if(p == std::string::npos) return v;
  return v.substr(p + 8, v.find_first_of(" )", p + 8) - p - 8);
}

std::string lz_preset_options(const std::string& preset) {
  if(preset == "default" || preset == "lastz") return std::string();
  // Whole chromosome comparison example of the LASTZ manual
  if(preset == "fast") return "--notransition --step=20";
  throw std::runtime_error("unknown LASTZ preset '" + preset + "' (default or fast; other settings with --engine-opts)");
}

namespace {
std::vector<std::string> split_args(const std::string& s) {
  std::vector<std::string> res;
  std::string              cur;
  bool                     in = false;
  char                     q  = 0;
  for(char c : s) {
    if(q) {
      if(c == q) q = 0;
      else cur.push_back(c);
    } else if(c == '"' || c == '\'') {
      q = c; in = true;
    } else if(isspace((unsigned char)c)) {
      if(in) { res.push_back(cur); cur.clear(); in = false; }
    } else {
      cur.push_back(c); in = true;
    }
  }
  if(in) res.push_back(cur);
  return res;
}

bool starts_with(const std::string& s, const char* p) { return s.compare(0, strlen(p), p) == 0; }

// One alignment of the general format
struct lz_row {
  size_t      t, q;
  hit         h;
  long long   score, nmatch;
};

const char* const lz_format = "--format=general:name1,zstart1,end1,name2,strand2,zstart2+,end2+,score,nmatch,cigarx";

bool parse_row(const std::string& line, lz_row& r) {
  const char* p = line.c_str();
  char*       e;
  if(*p != 'T') return false;
  r.t = strtoul(p + 1, &e, 10); if(*e != '\t') return false; p = e + 1;
  r.h.rs = strtoll(p, &e, 10);  if(*e != '\t') return false; p = e + 1;
  r.h.re = strtoll(p, &e, 10);  if(*e != '\t') return false; p = e + 1;
  if(*p != 'Q') return false;
  r.q = strtoul(p + 1, &e, 10); if(*e != '\t') return false; p = e + 1;
  if(*p != '+' && *p != '-') return false;
  r.h.rev = *p == '-'; p += 2;
  r.h.qs = strtoll(p, &e, 10);  if(*e != '\t') return false; p = e + 1;
  r.h.qe = strtoll(p, &e, 10);  if(*e != '\t') return false; p = e + 1;
  r.score = strtoll(p, &e, 10);  if(*e != '\t') return false; p = e + 1;
  r.nmatch = strtoll(p, &e, 10); if(*e != '\t') return false; p = e + 1;
  r.h.rid = (int32_t)r.t;
  r.h.primary = true;
  r.h.mapq = 255;
  r.h.cigar.clear();
  while(*p && *p != '\n' && *p != '\r') {
    uint32_t n = 1;
    if(isdigit((unsigned char)*p)) {
      n = strtoul(p, &e, 10);
      p = e;
    }
    uint32_t op;
    switch(*p) {
    case '=': op = 7; break;
    case 'X': op = 8; break;
    case 'M': op = 0; break;
    case 'I': op = 1; break;
    case 'D': op = 2; break;
    default: return false;
    }
    ++p;
    if(!r.h.cigar.empty() && (r.h.cigar.back() & 0xf) == op)
      r.h.cigar.back() += n << 4;
    else
      r.h.cigar.push_back(n << 4 | op);
  }
  return true;
}

// Sequential reader of the output of a job
class job_reader {
public:
  explicit job_reader(const std::string& path) : path_(path), is_(path) {
    if(!is_.good()) throw std::runtime_error("can't read LASTZ output '" + path + "'");
    advance();
  }
  bool          has() const { return has_; }
  const lz_row& row() const { return row_; }
  void advance() {
    has_ = false;
    while(std::getline(is_, line_)) {
      if(line_.empty() || line_[0] == '#') continue;
      if(!parse_row(line_, row_)) throw std::runtime_error("unexpected LASTZ output in '" + path_ + "': " + line_);
      has_ = true;
      break;
    }
    if(is_.bad()) throw std::runtime_error("error reading LASTZ output '" + path_ + "'");
  }
private:
  std::string   path_;
  std::ifstream is_;
  std::string   line_;
  lz_row        row_;
  bool          has_ = false;
};

// PAF line, as LASTZ --format=paf
void paf_line(std::ostream& os, const lz_row& r, const std::string& qname, int64_t qlen,
              const std::string& tname, int64_t tlen) {
  int64_t     alen = 0;
  std::string cg;
  uint32_t    m = 0;
  for(uint32_t c : r.h.cigar) {
    const uint32_t op = c & 0xf, n = c >> 4;
    alen += n;
    if(op == 0 || op == 7 || op == 8) { m += n; continue; }
    if(m) { cg += std::to_string(m) + "M"; m = 0; }
    cg += std::to_string(n) + (op == 1 ? "I" : "D");
  }
  if(m) cg += std::to_string(m) + "M";
  os << qname << '\t' << qlen << '\t' << r.h.qs << '\t' << r.h.qe << '\t' << (r.h.rev ? '-' : '+') << '\t'
     << tname << '\t' << tlen << '\t' << r.h.rs << '\t' << r.h.re << '\t' << r.nmatch << '\t' << alen
     << "\t255\tAS:i:" << r.score << "\tcg:Z:" << cg << '\n';
}
} // namespace

int lz_run(const engine_options& o, const char* ref_file, const char* qry_file,
           index_callback on_index, batch_callback on_batch) {
  std::string tried;
  const std::string exe = lastz::find_executable(&tried);
  if(exe.empty())
    throw std::runtime_error("the LASTZ executable (mummer-lastz) was not found (set MUMMER_LASTZ; tried: " + tried + ")");

  // Options: preset + user options. --unmask is a pseudo option for the
  // [unmask] action on the target and the query.
  std::vector<std::string> opts = split_args(lz_preset_options(o.preset));
  bool unmask = false, ambiguous = false;
  for(const auto& a : split_args(o.extra)) {
    if(a == "--unmask") { unmask = true; continue; }
    if(starts_with(a, "--format") || starts_with(a, "--output") || a == "--out" || starts_with(a, "--out=") ||
       starts_with(a, "--self") || starts_with(a, "--targetcapsule") || starts_with(a, "--writecapsule") ||
       starts_with(a, "--help") || starts_with(a, "--version") || starts_with(a, "--show") || a == "--tableonly")
      throw std::runtime_error("LASTZ option '" + a + "' is not allowed with nucmer --aligner lastz "
                               "(use lastz-mt for the LASTZ output formats)");
    if(a.size() < 3 || a[0] != '-' || a[1] != '-')
      throw std::runtime_error("unexpected LASTZ argument '" + a + "' in --engine-opts (options start with --)");
    if(starts_with(a, "--ambig")) ambiguous = true;
    opts.push_back(a);
  }
  lastz::split_policy policy = lastz::classify_options(opts);
  if(o.verbose && !policy.reason.empty() && o.threads > 1)
    std::cerr << "nucmer: LASTZ: " << policy.reason << ": "
              << (!policy.target && !policy.query && !policy.strand ? "single job"
                  : std::string("no split of the") + (!policy.target ? " target" : "") + (!policy.query ? " query" : "")
                  + (!policy.strand ? " strands" : ""))
              << '\n';

  lastz::run_options ro;
  ro.threads  = std::max(1, o.threads);
  ro.tmpdir   = o.tmpdir;
  ro.keep_tmp = o.keep_tmp;
  ro.verbose  = o.verbose;
  const char* progress = std::getenv("GENOASTRA_LASTZ_PROGRESS");
  if(progress && std::strcmp(progress, "1") == 0) ro.verbose = 2;
  ro.prog     = "nucmer";
  lastz::parallel_run run(ro, exe);
  const lastz::record_source tsrc = lastz::file_source(ref_file), qsrc = lastz::file_source(qry_file);
  lastz::file_spec tspec, qspec;
  tspec.file = ref_file;
  qspec.file = qry_file;
  if(unmask) { tspec.add("unmask"); qspec.add("unmask"); }
  run.prepare(tspec, &tsrc, qspec, &qsrc, policy, true);

  if((run.T.non_acgtn || run.Q.non_acgtn) && !ambiguous) {
    opts.push_back("--ambiguous=iupac");
    if(o.verbose)
      std::cerr << "nucmer: LASTZ: the sequences contain IUPAC ambiguity codes, using --ambiguous=iupac\n";
  }
  opts.push_back(lz_format);

  std::vector<ref_seq> refs;
  for(size_t i = 0; i < run.T.seqs.size(); ++i) refs.push_back(ref_seq { run.T.ids[i], run.T.seqs[i].len });
  on_index(refs);

  run.run(opts);
  const std::string msgs = run.job_messages();
  if(!msgs.empty() && o.verbose) std::cerr << msgs;

  // Merge in the order of a single run
  std::vector<std::unique_ptr<job_reader>> readers(run.jobs.size());
  size_t                                   cur_qg = (size_t)-1;
  std::vector<query_result>                batch;
  size_t                                   batch_size = 0, qi = 0;
  const size_t                             nt = run.T.groups.size();
  auto close_group = [&](size_t qg) {
    for(size_t tg = 0; tg < nt; ++tg)
      for(int s = 0; s < run.nstrands; ++s) {
        const size_t k = &run.get(tg, qg, s) - run.jobs.data();
        if(readers[k] && readers[k]->has())
          throw std::runtime_error("LASTZ output out of order in " + run.jobs[k].out);
        readers[k].reset();
      }
  };
  qsrc([&](const std::string& header, const std::string& seq) {
      const auto id = header.substr(0, header.find_first_of(" \t"));
      if(qi >= run.Q.group_of.size() || id != run.Q.ids[qi] || seq.size() != (size_t)run.Q.seqs[qi].len)
        throw std::runtime_error(std::string("query file '") + qry_file + "' changed during the alignment");
      const size_t qg = run.Q.group_of[qi];
      if(qg != cur_qg) {
        if(cur_qg != (size_t)-1) close_group(cur_qg);
        cur_qg = qg;
        for(size_t tg = 0; tg < nt; ++tg)
          for(int s = 0; s < run.nstrands; ++s) {
            const size_t k = &run.get(tg, qg, s) - run.jobs.data();
            readers[k].reset(new job_reader(run.jobs[k].out));
          }
      }
      batch.emplace_back();
      query_result& qr = batch.back();
      qr.name = id;
      qr.seq  = seq;
      std::ostringstream paf;
      for(int s = 0; s < run.nstrands; ++s)
        for(size_t tg = 0; tg < nt; ++tg) {
          job_reader& rd = *readers[&run.get(tg, qg, s) - run.jobs.data()];
          while(rd.has() && rd.row().q == qi) {
            const lz_row& r = rd.row();
            if(r.t >= run.T.seqs.size()) throw std::runtime_error("unexpected target in the LASTZ output");
            qr.hits.push_back(r.h);
            if(o.want_paf) paf_line(paf, r, qr.name, (int64_t)seq.size(), run.T.ids[r.t], run.T.seqs[r.t].len);
            rd.advance();
          }
        }
      qr.paf = paf.str();
      batch_size += seq.size() + qr.hits.size() * 64;
      ++qi;
      if(batch_size > ((size_t)64 << 20) || batch.size() >= 1000) {
        on_batch(batch);
        batch.clear();
        batch_size = 0;
      }
    });
  if(cur_qg != (size_t)-1) close_group(cur_qg);
  if(!batch.empty()) on_batch(batch);
  if(qi != run.Q.seqs.size()) throw std::runtime_error(std::string("query file '") + qry_file + "' changed during the alignment");
  return 0;
}

} // namespace alt
} // namespace mummer

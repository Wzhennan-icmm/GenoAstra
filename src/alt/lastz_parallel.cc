// Parallel execution of LASTZ: splitting of the inputs at sequence
// boundaries, job planning and execution by worker processes.

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <system_error>
#include <thread>
#include <unordered_set>

#include <fcntl.h>
#include <limits.h>
#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif
#include <signal.h>
#include <spawn.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

#include <mummer/lastz_parallel.hpp>
#include "gz_compat.hpp"

extern char** environ;

namespace mummer {
namespace lastz {

const char* const pad_name = "lastz-mt-pad";

namespace {
bool is_executable(const std::string& p) {
  struct stat st;
  return !p.empty() && stat(p.c_str(), &st) == 0 && S_ISREG(st.st_mode) && access(p.c_str(), X_OK) == 0;
}

std::string dirname_of(const std::string& p) {
  const auto s = p.find_last_of('/');
  return s == std::string::npos ? std::string(".") : (s == 0 ? std::string("/") : p.substr(0, s));
}

std::string self_exe() {
  char buf[PATH_MAX + 1];
#ifdef __APPLE__                    // macOS: no /proc
  uint32_t bsize = sizeof(buf);
  char     raw[PATH_MAX + 1];
  if(_NSGetExecutablePath(raw, &bsize) != 0 || !realpath(raw, buf)) return std::string();
  return buf;
#else
  const ssize_t n = readlink("/proc/self/exe", buf, PATH_MAX);
  if(n <= 0) return std::string();
  buf[n] = '\0';
  return buf;
#endif
}

bool starts_with(const std::string& s, const char* p) { return s.compare(0, strlen(p), p) == 0; }

std::string lower(std::string s) {
  for(auto& c : s) c = tolower((unsigned char)c);
  return s;
}
} // namespace

std::string find_executable(std::string* tried) {
  std::vector<std::string> cands;
  if(const char* e = getenv("MUMMER_LASTZ")) cands.push_back(e);
  const std::string self = self_exe();
  if(!self.empty()) {
    const std::string d = dirname_of(self);
    cands.push_back(d + "/mummer-lastz");
    cands.push_back(d + "/../mummer-lastz");        // libtool build tree (.libs/)
    cands.push_back(d + "/../libexec/mummer/mummer-lastz");
  }
#ifdef MUMMER_BINDIR
  cands.push_back(std::string(MUMMER_BINDIR) + "/mummer-lastz");
#endif
  if(const char* path = getenv("PATH")) {
    std::vector<std::string> dirs;
    std::string             p(path);
    size_t                  s = 0;
    while(true) {
      const size_t e = p.find(':', s);
      dirs.push_back(p.substr(s, e == std::string::npos ? std::string::npos : e - s));
      if(e == std::string::npos) break;
      s = e + 1;
    }
    for(const auto& d : dirs) if(!d.empty()) cands.push_back(d + "/mummer-lastz");
    for(const auto& d : dirs) if(!d.empty()) cands.push_back(d + "/lastz");
  }
  for(const auto& c : cands) {
    if(tried) { if(!tried->empty()) *tried += ", "; *tried += c; }
    if(is_executable(c)) {
      char buf[PATH_MAX + 1];
      return realpath(c.c_str(), buf) ? std::string(buf) : c;
    }
  }
  return std::string();
}

std::string executable_version(const std::string& exe) {
  const std::string cmd = "'" + exe + "' --version 2>&1";
  FILE* p = popen(cmd.c_str(), "r");
  if(!p) return std::string();
  char        buf[1024];
  std::string res;
  while(fgets(buf, sizeof(buf), p)) {
    if(res.empty() && strstr(buf, "version")) {
      res = buf;
      while(!res.empty() && (res.back() == '\n' || res.back() == '\r')) res.pop_back();
    }
  }
  pclose(p);
  return res;
}

//
// File specifiers
//
file_spec file_spec::parse(const std::string& s) {
  file_spec r;
  const size_t b = s.size() > 1 && s.back() == ']' ? s.rfind('[') : std::string::npos;
  if(b == std::string::npos || b == 0) {
    r.file = s;
    return r;
  }
  r.file = s.substr(0, b);
  const std::string a = s.substr(b + 1, s.size() - b - 2);
  size_t            st = 0;
  while(st <= a.size()) {
    const size_t e = a.find(',', st);
    const std::string act = a.substr(st, e == std::string::npos ? std::string::npos : e - st);
    if(!act.empty()) r.actions.push_back(act);
    if(e == std::string::npos) break;
    st = e + 1;
  }
  return r;
}

std::string file_spec::str() const {
  if(actions.empty()) return file;
  std::string r = file + "[";
  for(size_t i = 0; i < actions.size(); ++i) {
    if(i) r += ",";
    r += actions[i];
  }
  return r + "]";
}

bool file_spec::has(const std::string& a) const {
  return std::find(actions.begin(), actions.end(), a) != actions.end();
}
void file_spec::add(const std::string& a) {
  if(!has(a)) actions.push_back(a);
}
void file_spec::remove(const std::string& a) {
  actions.erase(std::remove(actions.begin(), actions.end(), a), actions.end());
}

std::string file_spec::nameparse() const {
  std::string rule = "core";
  for(const auto& a : actions) {
    if(starts_with(a, "nameparse=")) {
      const std::string v = a.substr(10);
      if(v == "darkspace" || v == "alnum" || v == "alphanum" || v == "core")
        rule = v == "alphanum" ? "alnum" : v;
      else
        return std::string();
    } else if(starts_with(a, "nickname=") || a == "revcomp" || starts_with(a, "subrange") || starts_with(a, "chores")) {
      return std::string(); // names or positions changed
    }
  }
  return rule;
}

// Same as shorten_header() of LASTZ (sequences.c)
std::string sequence_name(const std::string& header, const std::string& rule) {
  size_t h = 0;
  if(h < header.size() && header[h] == '>') ++h;
  auto skip_ws = [&](size_t i) { while(i < header.size() && isspace((unsigned char)header[i])) ++i; return i; };
  auto skip_dark = [&](size_t i) { while(i < header.size() && !isspace((unsigned char)header[i])) ++i; return i; };
  h = skip_ws(h);
  const char* rc = "reverse complement of ";
  if(header.compare(h, strlen(rc), rc) == 0) h = skip_ws(h + strlen(rc));
  const char* pos = "positions ";
  if(header.compare(h, strlen(pos), pos) == 0) {
    size_t hh = skip_ws(h + strlen(pos));
    hh = skip_dark(hh);
    hh = skip_ws(hh);
    if(header.compare(hh, 3, "of ") == 0) h = skip_ws(hh + 3);
  }
  h = skip_ws(h);
  size_t len = 0;
  if(rule == "alnum") {
    while(h + len < header.size() && (isalnum((unsigned char)header[h + len]) || header[h + len] == '_')) ++len;
    return header.substr(h, len);
  }
  const char* stop = rule == "darkspace" ? " \t" : " \t|:";
  while(h + len < header.size() && !strchr(stop, header[h + len])) ++len;
  for(const char* suf : { ".nib", ".2bit", ".hsx", ".fasta", ".fa" }) {
    const size_t sl = strlen(suf);
    if(len > sl && header.compare(h + len - sl, sl, suf) == 0) len -= sl;
  }
  return header.substr(h, len);
}

//
// Option classification
//
split_policy classify_options(const std::vector<std::string>& opts) {
  // Options that do not depend on other sequences than the (target,
  // query, strand) being aligned
  static const std::set<std::string> safe = {
    "--step", "--seed", "--transition", "--transitions", "--trans", "--notransition", "--notrans",
    "--hspthresh", "--hspthreshold", "--mspthresh", "--mspthreshold", "--gappedthresh", "--gappedthreshold",
    "--xdrop", "--ydrop", "--noxtrim", "--noytrim", "--noxdroptrim", "--noydroptrim",
    "--gap", "--scores", "--score", "--match", "--mismatch", "--unitscore", "--unitscores",
    "--ambiguous", "--ambig", "--ambiguousn", "--identity", "--coverage", "--continuity",
    "--filter", "--nofilter", "--gfextend", "--nogfextend", "--gapped", "--nogapped", "--ungapped",
    "--inner", "--exact", "--twins", "--notwins", "--seedqueue", "--word", "--recoverseeds",
    "--norecoverseeds", "--recoverhits", "--norecoverhits", "--entropy", "--noentropy",
    "--allgappedbounds", "--format", "--output", "--out", "--markend", "--readgroup",
    "--strand", "--plus", "--plusstrand", "--minus", "--minusstrand", "--both", "--bothstrands",
    "--mark", "--eqx", "--EQX", "--allocate", "--progress", "--noruntime", "--verbosity",
    "--gexverbosity", "--nostats", "--notruncationreport", "--force", "--nocensus", "--yasra",
    "--notrivial", "--nochain", "--nolaj"
  };
  // Options depending on all the target sequences: seed word counts, and
  // chaining (a single chain over all the target sequences, per strand)
  static const std::set<std::string> no_target = { "--maxwordcount", "--seed-quantile", "--chain" };
  // Options depending on all the alignments of a query sequence
  static const std::set<std::string> query_level = {
    "--queryhsplimit", "--queryhsplimit+", "--queryhspbest", "--querydepth", "--anyornone", "--limitperquery"
  };

  split_policy p;
  auto disable_all = [&](const std::string& why) {
    p.target = p.query = p.strand = false;
    if(p.reason.empty()) p.reason = why;
  };
  for(const auto& o : opts) {
    if(o.size() < 2 || o[0] != '-' || o[1] != '-') {
      disable_all("argument '" + o + "' is not an option");
      continue;
    }
    // Option name: up to '=' or ':' (except the format names with '+'/'-')
    size_t e = o.find_first_of("=:", 2);
    std::string name = o.substr(0, e);
    std::string val  = e == std::string::npos ? std::string() : o.substr(e + 1);
    // Format shortcuts (--maf, --sam-, ...) are not classified here
    static const std::set<std::string> fmt_short = {
      "--maf", "--maf+", "--maf-", "--axt", "--axt+", "--sam", "--sam-", "--softsam", "--softsam-",
      "--cigar", "--lav", "--lav+", "--MAF", "--MAF+", "--MAF-", "--AXT", "--AXT+", "--SAM", "--SAM-",
      "--CIGAR", "--LAV", "--gfa", "--GFA", "--waxt", "--blastz"
    };
    if(fmt_short.count(name)) continue;
    if(name == "--strand") {
      const std::string v = lower(val);
      if(v == "plus" || v == "minus") p.strand = false;
      continue;
    }
    if(name == "--plus" || name == "--plusstrand" || name == "--minus" || name == "--minusstrand") {
      p.strand = false;
      continue;
    }
    if(name == "--step") {
      const long st = atol(val.c_str());
      p.step = st > 0 ? (unsigned)st : 1;
      continue;
    }
    if(name == "--hspthresh" || name == "--hspthreshold" || name == "--gappedthresh" || name == "--gappedthreshold") {
      if(lower(val).find("top") != std::string::npos) {
        // top N or N%: depends on all the HSPs of the query (and strand)
        p.target = p.strand = false;
        if(p.reason.empty()) p.reason = o + " depends on all the HSPs of a query sequence";
      }
      continue;
    }
    if(safe.count(name)) continue;
    if(no_target.count(name)) {
      p.target = false;
      if(p.reason.empty()) p.reason = o + " depends on all the target sequences (target not split)";
      continue;
    }
    if(query_level.count(name)) {
      p.target = p.strand = false;
      if(p.reason.empty()) p.reason = o + " depends on all the alignments of a query sequence";
      continue;
    }
    disable_all("option " + name + " may depend on all the sequences (not split)");
  }
  return p;
}

//
// FASTA reading
//
record_source file_source(const std::string& path) {
  return [path](const std::function<void(const std::string&, const std::string&)>& f) {
    gzFile fp = path == "-" ? gzdopen(0, "r") : gzopen(path.c_str(), "r");
    if(!fp) throw std::runtime_error("can't open '" + path + "': " + strerror(errno));
    struct close_input {
      gzFile file;
      ~close_input() { gzclose(file); }
    } guard{fp};
    gzbuffer(fp, 1 << 20);
    std::string header, seq;
    bool        in = false;
    char        buf[1 << 16];
    std::string line;
    auto flush = [&]() { if(in) f(header, seq); };
    while(true) {
      line.clear();
      bool got = false;
      while(gzgets(fp, buf, sizeof(buf))) {
        got = true;
        line += buf;
        if(!line.empty() && line.back() == '\n') break;
      }
      if(!got) break;
      while(!line.empty() && (line.back() == '\n' || line.back() == '\r')) line.pop_back();
      if(!line.empty() && line[0] == '>') {
        flush();
        header.assign(line, 1, std::string::npos);
        seq.clear();
        in = true;
      } else if(in) {
        for(char c : line)
          if(!isspace((unsigned char)c)) seq.push_back(c);
      } else if(!line.empty() && line[0] != ';') {
        throw std::runtime_error("'" + path + "' is not a FASTA file");
      }
    }
    flush();
    int         err;
    const char* msg = gzerror(fp, &err);
    if(err != Z_OK && err != Z_STREAM_END)
      throw std::runtime_error("error reading '" + path + "': " + (msg ? msg : "unknown error"));
  };
}

namespace {
// Is the file a FASTA file (possibly gzipped)?
bool is_fasta(const std::string& path) {
  gzFile fp = gzopen(path.c_str(), "r");
  if(!fp) return false;
  int c;
  while((c = gzgetc(fp)) != -1 && isspace(c)) ;
  gzclose(fp);
  return c == '>';
}
} // namespace

//
// Parallel run
//
parallel_run::parallel_run(const run_options& o, const std::string& exe) : opts_(o), exe_(exe) {
  std::string parent = opts_.tmpdir;
  if(parent.empty()) {
    const char* t = getenv("TMPDIR");
    parent = t && *t ? t : "/tmp";
  }
  std::string tmpl = parent + "/lastz-mt.XXXXXX";
  std::vector<char> buf(tmpl.begin(), tmpl.end());
  buf.push_back('\0');
  if(!mkdtemp(buf.data()))
    throw std::runtime_error("can't create a temporary directory in '" + parent + "': " + strerror(errno));
  workdir_ = buf.data();
}

parallel_run::~parallel_run() {
  if(opts_.keep_tmp) {
    if(opts_.verbose) std::cerr << opts_.prog << ": temporary files kept in " << workdir_ << '\n';
    return;
  }
  for(const auto& f : files_) unlink(f.c_str());
  rmdir(workdir_.c_str());
}

std::string parallel_run::new_file(const std::string& name) {
  files_.push_back(workdir_ + "/" + name);
  return files_.back();
}

// Find the smallest possible maximum length for contiguous, whole-query
// groups. For a fixed limit, filling each group greedily uses the fewest
// groups. A feasible partition can always be split further at record boundaries.
static int64_t query_group_limit(const side& S, size_t ngroups) {
  int64_t lo = 0, hi = 0;
  for(const auto& seq : S.seqs) {
    if(seq.len < 0 || seq.len > INT64_MAX - hi)
      throw std::overflow_error("LASTZ query length exceeds 64-bit range");
    lo = std::max(lo, seq.len);
    hi += seq.len;
  }
  if(ngroups == 1) return hi;
  if(ngroups == S.seqs.size()) return lo;
  while(lo < hi) {
    const int64_t limit = lo + (hi - lo) / 2;
    int64_t len = 0;
    size_t groups = 1;
    for(const auto& seq : S.seqs) {
      if(seq.len > limit - len) {
        if(++groups > ngroups) break;
        len = 0;
      }
      len += seq.len;
    }
    if(groups > ngroups) lo = limit + 1;
    else hi = limit;
  }
  return lo;
}

void parallel_run::plan_groups(side& S, size_t ngroups, bool target, const std::string& prefix,
                               const record_source* src, unsigned step) {
  S.groups.clear();
  S.group_of.assign(S.seqs.size(), 0);
  if(!S.split) {
    side::group g { 0, S.seqs.size(), S.total, S.spec.str() };
    S.groups.push_back(g);
    return;
  }
  ngroups = std::max<size_t>(1, std::min(ngroups, S.seqs.size()));
  // Keep target boundaries unchanged: LASTZ's diagonal hash uses target
  // positions. For queries, reserve one record for each remaining group.
  const double gsize = (double)S.total / ngroups;
  const int64_t qlimit = target ? 0 : query_group_limit(S, ngroups);
  side::group  cur { 0, 0, 0, std::string() };
  for(size_t i = 0; i < S.seqs.size(); ++i) {
    const size_t remaining = ngroups - S.groups.size() - 1;
    const bool cut = target ? (double)(cur.len + S.seqs[i].len) > gsize * 1.05
                            : S.seqs[i].len > qlimit - cur.len || S.seqs.size() - i == remaining;
    if(cur.last > cur.first && remaining > 0 && cut) {
      S.groups.push_back(cur);
      cur = side::group { i, i, 0, std::string() };
    }
    cur.last = i + 1;
    cur.len += S.seqs[i].len;
    S.group_of[i] = S.groups.size();
  }
  if(cur.last > cur.first) S.groups.push_back(cur);

  // Write the chunk files. The target chunks are partitioned (multiple
  // action) as the whole target of a single run, where the sequence i
  // starts at position 1 + sum_{j<i} (len_j + 1). LASTZ uses the target
  // positions that are multiples of --step: with step > 1, a padding
  // sequence of N is put first so that the positions of the sequences are
  // the same as in the single run, modulo the step.
  std::vector<std::string> names;
  std::vector<int64_t>     pads(S.groups.size(), 0);
  int64_t                  start = 1;
  for(size_t g = 0; g < S.groups.size(); ++g) {
    names.push_back(new_file(prefix + std::to_string(g) + ".fa"));
    file_spec cs = S.spec;
    cs.file = names.back();
    if(target) cs.add("multiple");
    S.groups[g].spec = cs.str();
    if(target && step > 1) {
      int64_t d = ((start - 2) % (int64_t)step + step) % step;
      if(d == 0) d = step;
      // the first group needs no padding if it starts at position 1
      pads[g] = (start == 1) ? 0 : d;
    }
    for(size_t i = S.groups[g].first; i < S.groups[g].last; ++i) start += S.seqs[i].len + 1;
  }
  size_t        idx = 0, curg = (size_t)-1;
  std::ofstream os;
  auto close_chunk = [&]() {
    if(!os.is_open()) return;
    os.close();
    if(os.fail()) throw std::runtime_error("error writing LASTZ chunk '" + names[curg] + "'");
  };
  (*src)([&](const std::string& header, const std::string& seq) {
      if(idx >= S.group_of.size() || seq.size() != (size_t)S.seqs[idx].len ||
         header.substr(0, header.find_first_of(" \t")) != S.ids[idx])
        throw std::runtime_error("LASTZ input changed while splitting");
      const size_t g = S.group_of[idx];
      if(g != curg) {
        close_chunk();
        os.open(names[g]);
        if(!os.good()) throw std::runtime_error("can't write '" + names[g] + "'");
        curg = g;
        if(pads[g] > 0) os << '>' << pad_name << '\n' << std::string(pads[g], 'N') << '\n';
      }
      if(S.tokens) os << '>' << prefix << idx << '\n';
      else os << '>' << header << '\n';
      for(size_t p = 0; p < seq.size(); p += 100) {
        os.write(seq.data() + p, std::min<size_t>(100, seq.size() - p));
        os.put('\n');
      }
      ++idx;
    });
  close_chunk();
  if(idx != S.group_of.size()) throw std::runtime_error("LASTZ input shrank while splitting");
}

void parallel_run::prepare(const file_spec& target, const record_source* tsrc,
                           const file_spec& query, const record_source* qsrc,
                           const split_policy& policy, bool tokens) {
  T = side(); Q = side();
  T.spec = target;
  Q.spec = query;
  T.tokens = Q.tokens = tokens;
  const bool parallel = opts_.threads > 1;

  // Which sides can be split
  static const std::set<std::string> ok_actions = { "multiple", "unmask", "format=fasta" };
  auto splittable_actions = [&](const file_spec& s, bool is_query) {
    for(const auto& a : s.actions) {
      if(ok_actions.count(a)) continue;
      if(starts_with(a, "nameparse=") && !s.nameparse().empty()) continue;
      return false;
    }
    if(is_query && s.has("multiple")) return false;
    return true;
  };
  // The target is parsed only to be split. The query is parsed whenever
  // possible: the names of its sequences are needed to merge the outputs
  // of the jobs (unless there is a single job).
  record_source     tfile, qfile;
  const std::string qrule = Q.spec.nameparse();
  if(!tsrc && (tokens || (parallel && policy.target && splittable_actions(T.spec, false) && is_fasta(T.spec.file)))) {
    tfile = file_source(T.spec.file);
    tsrc  = &tfile;
  }
  if(!qsrc && (tokens || (parallel && !qrule.empty() && !Q.spec.has("multiple") && is_fasta(Q.spec.file)))) {
    qfile = file_source(Q.spec.file);
    qsrc  = &qfile;
  }
  if(tokens && (!tsrc || !qsrc)) throw std::logic_error("token mode requires record sources");
  T.split = tsrc && (tokens || policy.target);
  Q.split = qsrc && (tokens || (policy.query && splittable_actions(Q.spec, true)));
  const bool names_known = tokens || (qsrc && !qrule.empty());

  auto scan = [](side& S, const record_source* src, const std::string& rule) {
    (*src)([&](const std::string& header, const std::string& seq) {
        S.seqs.push_back(seq_info { rule.empty() ? std::string() : sequence_name(header, rule), (int64_t)seq.size() });
        S.ids.push_back(header.substr(0, header.find_first_of(" \t")));
        S.total += seq.size();
        for(char c : seq) {
          switch(c) {
          case 'A': case 'C': case 'G': case 'T': case 'N':
          case 'a': case 'c': case 'g': case 't': case 'n': break;
          default: ++S.non_acgtn;
          }
        }
      });
  };
  if(T.split) scan(T, tsrc, T.spec.nameparse());
  if(qsrc) scan(Q, qsrc, qrule.empty() ? std::string("core") : qrule);
  if(T.split && T.seqs.empty()) throw std::runtime_error("no sequence in '" + T.spec.file + "'");
  if(Q.split && Q.seqs.empty()) throw std::runtime_error("no sequence in '" + Q.spec.file + "'");
  if(tokens) {
    for(size_t i = 0; i < T.seqs.size(); ++i) T.seqs[i].name = "T" + std::to_string(i);
    for(size_t i = 0; i < Q.seqs.size(); ++i) Q.seqs[i].name = "Q" + std::to_string(i);
  }

  // Number of groups. Without the query names, a single job.
  nstrands = parallel && policy.strand && names_known ? 2 : 1;
  const size_t want = parallel ? (size_t)std::ceil((double)opts_.threads * opts_.jobs_per_thread / nstrands) : 1;
  size_t     nt = 1, nq = 1;
  const bool st = T.split && policy.target && parallel && names_known, sq = Q.split && policy.query && parallel;
  if(st && sq) {
    nt = std::min(T.seqs.size(), (size_t)std::ceil(std::sqrt((double)want)));
    // the query groups make up for a target with few sequences
    nq = std::min(Q.seqs.size(), (size_t)std::ceil((double)want / nt));
  } else if(st) {
    nt = std::min(T.seqs.size(), want);
  } else if(sq) {
    nq = std::min(Q.seqs.size(), want);
  }
  plan_groups(T, nt, true, "T", tsrc, policy.step);
  plan_groups(Q, nq, false, "Q", qsrc, 1);

  // Jobs
  jobs.clear();
  for(size_t tg = 0; tg < T.groups.size(); ++tg)
    for(size_t qg = 0; qg < Q.groups.size(); ++qg)
      for(int s = 0; s < nstrands; ++s) {
        job j;
        j.tg = tg; j.qg = qg;
        j.strand = nstrands == 1 ? 0 : s + 1;
        j.cost = (double)std::max<int64_t>(1, T.groups[tg].len) * std::max<int64_t>(1, Q.groups[qg].len);
        const std::string base = "job." + std::to_string(tg) + "." + std::to_string(qg) + "." + std::to_string(s);
        j.out = new_file(base + ".out");
        j.err = new_file(base + ".err");
        jobs.push_back(j);
      }
}

std::vector<std::string> parallel_run::command(const job& j, const std::vector<std::string>& opts) const {
  std::vector<std::string> cmd;
  cmd.push_back(exe_);
  cmd.push_back(T.groups[j.tg].spec);
  cmd.push_back(Q.groups[j.qg].spec);
  for(const auto& o : opts) {
    std::string a = o;
    const size_t p = a.find("@OUT@");
    if(p != std::string::npos) a.replace(p, 5, j.out);
    cmd.push_back(a);
  }
  if(j.strand == 1) cmd.push_back("--strand=plus");
  if(j.strand == 2) cmd.push_back("--strand=minus");
  return cmd;
}

void parallel_run::run(const std::vector<std::string>& opts) {
  bool out_in_opts = false;
  for(const auto& o : opts) if(o.find("@OUT@") != std::string::npos) out_in_opts = true;

  // Largest jobs first
  std::vector<size_t> order(jobs.size());
  for(size_t i = 0; i < order.size(); ++i) order[i] = i;
  std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return jobs[a].cost > jobs[b].cost; });

  const int           nthreads = std::max(1, std::min<int>(opts_.threads, jobs.size()));
  std::atomic<size_t> next(0);
  size_t              done = 0;
  std::atomic<bool>   failed(false);
  std::mutex          mtx;
  std::condition_variable cancel;
  std::string         error;

  // Called with mtx held. Each worker owns its PID until it has reaped it;
  // never signal another thread's possibly already reaped (and reused) PID.
  auto fail = [&](const std::string& why) {
    if(failed) return;
    failed = true;
    error = why;
    cancel.notify_all();
  };

  if(opts_.verbose)
    std::cerr << opts_.prog << ": " << jobs.size() << " LASTZ job" << (jobs.size() > 1 ? "s" : "") << " ("
              << T.groups.size() << " target x " << Q.groups.size() << " query group"
              << (Q.groups.size() > 1 ? "s" : "") << " x " << nstrands << " strand" << (nstrands > 1 ? "s" : "")
              << ") on " << nthreads << " worker" << (nthreads > 1 ? "s" : "") << '\n';

  auto worker = [&]() {
    while(!failed) {
      const size_t k = next++;
      if(k >= order.size()) break;
      job& j = jobs[order[k]];
      const std::vector<std::string> cmd = command(j, opts);
      std::vector<char*>             argv;
      for(const auto& a : cmd) argv.push_back(const_cast<char*>(a.c_str()));
      argv.push_back(nullptr);

      using clock = std::chrono::steady_clock;
      const auto start = clock::now();
      pid_t pid = -1;
      auto describe = [&]() {
        std::ostringstream msg;
        msg << "job " << order[k] + 1 << '/' << jobs.size()
            << " T" << j.tg << " Q" << j.qg << " strand="
            << (j.strand == 1 ? "+" : j.strand == 2 ? "-" : "default") << " pid=" << pid;
        return msg.str();
      };
      {
        std::lock_guard<std::mutex> lk(mtx);
        if(failed) break;
        posix_spawn_file_actions_t fa;
        int r = posix_spawn_file_actions_init(&fa);
        if(!r) {
          if(!out_in_opts)
            r = posix_spawn_file_actions_addopen(&fa, 1, j.out.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
          else
            r = posix_spawn_file_actions_addopen(&fa, 1, "/dev/null", O_WRONLY, 0);
          if(!r) r = posix_spawn_file_actions_addopen(&fa, 2, j.err.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
          if(!r) r = posix_spawn_file_actions_addopen(&fa, 0, "/dev/null", O_RDONLY, 0);
          if(!r) r = posix_spawn(&pid, exe_.c_str(), &fa, nullptr, argv.data(), environ);
          posix_spawn_file_actions_destroy(&fa);
        }
        if(r) {
          fail("can't execute '" + exe_ + "': " + strerror(r));
          break;
        }
        if(opts_.verbose > 1) std::cerr << opts_.prog << ": " << describe() << " started\n";
      }

      // Wake promptly on a sibling's failure, including spawn failures.
      // Back off while a long alignment runs. No scheduler lock during waitpid.
      int st = 0;
      int delay_ms = 1;
      bool terminating = false, killed = false;
      clock::time_point deadline;
      while(true) {
        const pid_t w = waitpid(pid, &st, WNOHANG);
        if(w == pid) break;
        if(w < 0) {
          const int err = errno;
          if(err == EINTR) continue;
          std::lock_guard<std::mutex> lk(mtx);
          fail(describe() + ": waitpid failed: " + strerror(err));
          return;
        }
        if(failed && !terminating) {
          kill(pid, SIGTERM);
          terminating = true;
          deadline = clock::now() + std::chrono::seconds(2);
        } else if(terminating && !killed && clock::now() >= deadline) {
          kill(pid, SIGKILL);
          killed = true;
        }
        std::unique_lock<std::mutex> lk(mtx);
        cancel.wait_for(lk, std::chrono::milliseconds(delay_ms), [&] { return !terminating && failed.load(); });
        delay_ms = std::min(50, delay_ms * 2);
      }

      std::lock_guard<std::mutex> lk(mtx);
      j.status = WIFEXITED(st) ? WEXITSTATUS(st) : 128 + (WIFSIGNALED(st) ? WTERMSIG(st) : 0);
      if(j.status != 0 && !failed) {
        std::ifstream      es(j.err);
        std::ostringstream msg;
        msg << "LASTZ job failed (exit status " << j.status << "):";
        for(const auto& a : cmd) msg << ' ' << a;
        msg << '\n' << es.rdbuf();
        fail(msg.str());
      }
      ++done;
      if(opts_.verbose > 1) {
        const auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(clock::now() - start).count();
        std::cerr << opts_.prog << ": " << describe() << " finished status=" << j.status << " elapsed_ms=" << ms
                  << " completed=" << done << '/' << jobs.size() << '\n';
      }
    }
  };
  std::vector<std::thread> threads;
  threads.reserve(nthreads);
  try {
    for(int i = 0; i < nthreads; ++i) threads.emplace_back(worker);
  } catch(const std::system_error& e) {
    std::lock_guard<std::mutex> lk(mtx);
    fail(std::string("can't start LASTZ scheduler thread: ") + e.what());
  }
  for(auto& t : threads) t.join();
  if(failed) throw std::runtime_error(error);
}

std::string parallel_run::job_messages() const {
  std::unordered_set<std::string> seen;
  std::string                     res;
  for(const auto& j : jobs) {
    std::ifstream is(j.err);
    std::string   line;
    while(std::getline(is, line))
      if(seen.insert(line).second) res += line + '\n';
  }
  return res;
}

} // namespace lastz
} // namespace mummer

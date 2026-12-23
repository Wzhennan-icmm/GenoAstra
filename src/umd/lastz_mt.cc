// lastz-mt: multi-threaded LASTZ.
//
//   lastz-mt -t N target[actions] query[actions] [LASTZ options]
//
// Same command line and same output as LASTZ: the target and the query are
// split at sequence boundaries, the pieces are aligned by N parallel LASTZ
// worker processes, and their outputs are merged back in the order of a
// single LASTZ run, for the formats general, mapping, segments, paf, cigar,
// differences, sam, maf, axt and their variants. With other formats, or
// options that depend on all the sequences at once, the splits that would
// change the result are disabled (down to a single LASTZ process). See
// lastz_parallel.hpp for the exactness of the splits.

#include <unistd.h>

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include <mummer/lastz_parallel.hpp>

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif
#ifndef PACKAGE_VERSION
#define PACKAGE_VERSION "unknown"
#endif

namespace lz = mummer::lastz;

namespace {

const char* const markend_line = "# lastz end-of-file";

void usage(std::ostream& os) {
  os << "Usage: lastz-mt [-t N] [lastz-mt options] target[actions] query[actions] [LASTZ options]\n"
        "\n"
        "Multi-threaded LASTZ: the target and the query are split at sequence boundaries\n"
        "and aligned by N parallel LASTZ processes, whose outputs are merged in the order\n"
        "of a single LASTZ process. Query and strand splits give exactly the output of a\n"
        "single process; target splits too, except possibly for rare seed hits affected\n"
        "by the diagonal hash collisions of LASTZ on targets > 4 Mbp (--mt-exact: no\n"
        "target split).\n"
        "\n"
        "lastz-mt options:\n"
        "  -t, --threads=N           number of parallel LASTZ processes (default: all CPUs)\n"
        "      --mt-jobs=N           target number of jobs per thread (default 3)\n"
        "      --tmpdir=DIR          directory of the temporary files (default $TMPDIR or /tmp)\n"
        "      --keep-tmp            do not remove the temporary files\n"
        "      --mt-exact            do not split the target (query and strand splits only):\n"
        "                            always byte for byte identical to a single LASTZ run\n"
        "      --lastz=PATH          LASTZ executable (default: mummer-lastz, $MUMMER_LASTZ, lastz)\n"
        "      --mt-verbose          print the job plan and progress\n"
        "      --mt-help             this help (--help is the help of LASTZ)\n"
        "      --mt-version          version\n"
        "\n"
        "Parallel output formats: general[-][:fields], mapping[-], segments, paf[:minimap2],\n"
        "cigar, differences, sam[-], softsam[-] (+eqx), maf, maf+, maf-, axt, axt+.\n"
        "Other formats (lav, the LASTZ default, text, blastn, rdotplot, ...) run as a\n"
        "single LASTZ process.\n";
}

std::string lower(std::string s) {
  for(auto& c : s) c = tolower((unsigned char)c);
  return s;
}
bool starts_with(const std::string& s, const char* p) { return s.compare(0, strlen(p), p) == 0; }

std::vector<std::string> split(const std::string& s, char sep) {
  std::vector<std::string> res;
  size_t                   st = 0;
  while(true) {
    const size_t e = s.find(sep, st);
    res.push_back(s.substr(st, e == std::string::npos ? std::string::npos : e - st));
    if(e == std::string::npos) break;
    st = e + 1;
  }
  return res;
}

//
// Output formats
//
enum fmt_class { F_TAB, F_SAM, F_MAF, F_AXT, F_UNSUPPORTED };
struct fmt_info {
  fmt_class   cls        = F_UNSUPPORTED;
  std::string name       = "lav";
  char        header     = 0;    // leading header lines start with this character
  int         qcol       = -1;   // column of the query name
  char        sep        = '\t';
  bool        strip_last = false; // name2 column added to the field list: remove it
  int         number_col = -1;   // alignment number column: renumber
  int         number_base = 1;
  int         arg_index  = -1;   // index of the format option
  bool        no_target_split = false;
  std::string job_arg;           // format option of the jobs, if changed
};

fmt_info output_format(const std::vector<std::string>& opts) {
  fmt_info f;
  for(size_t i = 0; i < opts.size(); ++i) {
    const std::string& o = opts[i];
    std::string        v;
    if(starts_with(o, "--format=")) {
      v = o.substr(9);
    } else {
      static const char* shorts[] = { "--maf", "--maf+", "--maf-", "--axt", "--axt+", "--sam", "--sam-",
                                      "--softsam", "--softsam-", "--cigar", "--lav", "--lav+", "--gfa",
                                      "--waxt", "--sam+eqx", "--sam+eqx-", "--softsam+eqx", "--softsam+eqx-",
                                      "--lav+text", "--text+lav", "--lavscore", "--gfanoscore",
                                      "--mafsegments", "--mafsegments+", "--mafsegments-" };
      bool found = false;
      for(const char* s : shorts)
        if(lower(o) == s) { v = o.substr(2); found = true; }
      if(!found) continue;
    }
    f = fmt_info();
    f.name      = v;
    f.arg_index = i;
    const std::string lv = lower(v);
    std::string       base = lv, fields;
    const size_t      colon = v.find(':');
    if(colon != std::string::npos) {
      base   = lv.substr(0, colon);
      fields = v.substr(colon + 1);
    }
    if(base == "general" || base == "gen" || base == "general-" || base == "gen-") {
      f.cls    = F_TAB;
      f.header = base.back() == '-' ? 0 : '#';
      if(fields.empty()) {
        f.qcol = 6; // score name1 strand1 size1 zstart1 end1 name2 ...
      } else {
        const auto flist = split(fields, ',');
        for(size_t k = 0; k < flist.size(); ++k) {
          if(flist[k] == "name2") f.qcol = k;
          if(flist[k] == "number") { f.number_col = k; f.number_base = 1; }
          if(flist[k] == "znumber") { f.number_col = k; f.number_base = 0; }
        }
        if(f.qcol < 0) {
          f.qcol       = flist.size();
          f.strip_last = true;
          f.job_arg    = (starts_with(o, "--format=") ? o : "--format=" + v) + ",name2";
        }
      }
    } else if(colon == std::string::npos && (lv == "mapping" || lv == "mapping-")) {
      f.cls = F_TAB; f.header = lv == "mapping" ? '#' : 0; f.qcol = 3;
    } else if(lv == "segments") { // HSPs in the order of discovery along the query: target not split
      f.cls = F_TAB; f.header = '#'; f.qcol = 3; f.no_target_split = true;
    } else if(lv == "paf" || lv == "paf:minimap2") {
      f.cls = F_TAB; f.qcol = 0;
    } else if(lv == "cigar") {
      f.cls = F_TAB; f.qcol = 1; f.sep = ' ';
    } else if(lv == "differences") {
      f.cls = F_TAB; f.qcol = 5;
    } else if(lv == "sam" || lv == "sam-" || lv == "softsam" || lv == "softsam-" || lv == "sam+eqx" ||
              lv == "sam+eqx-" || lv == "softsam+eqx" || lv == "softsam+eqx-") {
      f.cls = F_SAM; f.header = lv.back() == '-' ? 0 : '@'; f.qcol = 0;
    } else if(lv == "maf" || lv == "maf+" || lv == "maf-") {
      f.cls = F_MAF;
    } else if(lv == "axt" || lv == "axt+") {
      f.cls = F_AXT;
    } else {
      f.cls = F_UNSUPPORTED;
    }
  }
  return f;
}

bool record_comment(const std::string& l) {
  static const char* pfx[] = { "# identity=", "# coverage=", "# continuity=", "# cigar=", "# diagonal=" };
  for(const char* p : pfx)
    if(starts_with(l, p)) return true;
  return false;
}

std::string field(const std::string& line, int col, char sep) {
  size_t s = 0;
  for(int c = 0; c < col; ++c) {
    s = line.find(sep, s);
    if(s == std::string::npos) return std::string();
    ++s;
  }
  const size_t e = line.find(sep, s);
  return line.substr(s, e == std::string::npos ? std::string::npos : e - s);
}

std::string strip_last_col(const std::string& line, char sep) {
  const size_t p = line.rfind(sep);
  return p == std::string::npos ? line : line.substr(0, p);
}

std::string replace_col(const std::string& line, int col, char sep, const std::string& v) {
  size_t s = 0;
  for(int c = 0; c < col; ++c) {
    s = line.find(sep, s);
    if(s == std::string::npos) return line;
    ++s;
  }
  const size_t e = line.find(sep, s);
  return line.substr(0, s) + v + (e == std::string::npos ? std::string() : line.substr(e));
}

// Sequential reader of the records of a job output
class reader {
public:
  reader(const std::string& path, const fmt_info& f) : path_(path), f_(f), is_(path) {
    if(!is_.good()) throw std::runtime_error("can't read '" + path + "'");
    // Header
    bool more = getline();
    if(f_.cls == F_TAB || f_.cls == F_SAM) {
      while(more && f_.header && !line_.empty() && line_[0] == f_.header && line_ != markend_line) {
        header_.push_back(f_.strip_last ? strip_last_col(line_, f_.sep) : line_);
        more = getline();
      }
    } else { // MAF / AXT: comment lines up to the first record
      while(more && !line_.empty() && line_[0] == '#' && !record_comment(line_) && line_ != markend_line) {
        header_.push_back(line_);
        more = getline();
      }
    }
    pending_ = more;
    advance();
  }

  const std::vector<std::string>& header() const { return header_; }
  bool               has() const { return has_; }
  const std::string& name() const { return name_; }
  const std::string& text() const { return text_; }
  bool               markend() const { return markend_; }

  void advance() {
    has_ = false;
    text_.clear();
    while(pending_ || getline()) {
      pending_ = false;
      if(line_ == markend_line) { markend_ = true; continue; }
      if(f_.cls == F_TAB || f_.cls == F_SAM) {
        if(line_.empty()) continue;
        name_ = field(line_, f_.qcol, f_.sep);
        text_ = f_.strip_last ? strip_last_col(line_, f_.sep) : line_;
        has_  = true;
        return;
      }
      // Blocks: [comments] start line, lines, blank line
      if(line_.empty()) continue;
      int nsline = 0;
      while(true) {
        text_ += line_;
        text_ += '\n';
        if(f_.cls == F_MAF && starts_with(line_, "s ")) {
          if(++nsline == 2) name_ = field(line_, 1, ' ');
        }
        if(f_.cls == F_AXT && !line_.empty() && isdigit((unsigned char)line_[0])) {
          std::istringstream ls(line_);
          std::string        tok;
          for(int k = 0; k < 5 && (ls >> tok); ++k) ;
          name_ = tok;
        }
        if(line_.empty()) break;
        if(!getline()) break;
        if(line_ == markend_line) { markend_ = true; break; }
      }
      has_ = true;
      return;
    }
  }

private:
  bool getline() {
    if(!std::getline(is_, line_)) {
      if(is_.bad()) throw std::runtime_error("error reading '" + path_ + "'");
      return false;
    }
    if(!line_.empty() && line_.back() == '\r') line_.pop_back();
    return true;
  }
  std::string              path_;
  fmt_info                 f_;
  std::ifstream            is_;
  std::string              line_;
  bool                     pending_ = false;
  std::vector<std::string> header_;
  bool                     has_     = false;
  bool                     markend_ = false;
  std::string              name_, text_;
};

// Header line echoing the command line (maf / axt): remove the options
// added to the job and restore the output file name
std::string fix_echo(std::string line, const lz::job& j, const std::string& user_out) {
  const char* const inj[] = { nullptr, "--strand=plus ", "--strand=minus " };
  if(j.strand) {
    const std::string s = inj[j.strand];
    if(line.size() >= s.size() && line.compare(line.size() - s.size(), s.size(), s) == 0)
      line.erase(line.size() - s.size());
  }
  if(!user_out.empty()) {
    const std::string jo = "--output=" + j.out + " ";
    const size_t      p  = line.find(jo);
    if(p != std::string::npos) line.replace(p, jo.size(), user_out + " ");
  }
  return line;
}

void merge(const lz::parallel_run& run, const fmt_info& f, const std::string& user_out, std::ostream& os) {
  const size_t nt = run.T.groups.size(), nq = run.Q.groups.size();
  const int    ns = run.nstrands;
  bool         markend = false;
  uint64_t     number  = 0;

  // Header
  {
    reader            r0(run.get(0, 0, 0).out, f);
    const lz::job&    j0 = run.get(0, 0, 0);
    if(f.cls == F_SAM) {
      std::vector<std::string> pre, post;
      bool                     seen_sq = false;
      for(const auto& l : r0.header()) {
        if(starts_with(l, "@SQ")) { seen_sq = true; continue; }
        (seen_sq ? post : pre).push_back(l);
      }
      for(const auto& l : pre) os << l << '\n';
      const std::string pad_sq = std::string("@SQ\tSN:") + lz::pad_name + "\t";
      for(size_t tg = 0; tg < nt; ++tg) {
        reader r(run.get(tg, 0, 0).out, f);
        for(const auto& l : r.header())
          if(starts_with(l, "@SQ") && !starts_with(l, pad_sq.c_str())) os << l << '\n';
      }
      for(const auto& l : post) os << l << '\n';
    } else {
      for(const auto& l : r0.header()) {
        if((f.cls == F_MAF || f.cls == F_AXT) && starts_with(l, "# lastz")) os << fix_echo(l, j0, user_out) << '\n';
        else os << l << '\n';
      }
    }
  }

  // Records, in the order of a single run
  std::vector<std::unique_ptr<reader>> readers(nt * ns);
  for(size_t qg = 0; qg < nq; ++qg) {
    for(size_t tg = 0; tg < nt; ++tg)
      for(int s = 0; s < ns; ++s) readers[tg * ns + s].reset(new reader(run.get(tg, qg, s).out, f));
    const auto& G = run.Q.groups[qg];
    for(size_t qi = G.first; qi < G.last; ++qi) {
      const std::string& name = run.Q.seqs[qi].name;
      for(int s = 0; s < ns; ++s)
        for(size_t tg = 0; tg < nt; ++tg) {
          reader& r = *readers[tg * ns + s];
          while(r.has() && r.name() == name) {
            if(f.number_col >= 0) {
              os << replace_col(r.text(), f.number_col, f.sep, std::to_string(number + f.number_base)) << '\n';
            } else if(f.cls == F_AXT) {
              // renumber the summary line (after the comment lines of axt+)
              const std::string& t = r.text();
              size_t             b = 0;
              while(b < t.size() && t[b] == '#') b = t.find('\n', b) + 1;
              const size_t sp = t.find(' ', b);
              os << t.substr(0, b) << number << t.substr(sp);
            } else if(f.cls == F_MAF) {
              os << r.text();
            } else {
              os << r.text() << '\n';
            }
            ++number;
            r.advance();
          }
        }
    }
    for(size_t k = 0; k < readers.size(); ++k) {
      if(readers[k]->has())
        throw std::runtime_error("unexpected order of the alignments in '" + run.get(k / ns, qg, k % ns).out +
                                 "' (query '" + readers[k]->name() + "')");
      markend = markend || readers[k]->markend();
      readers[k].reset();
    }
  }
  if(markend) os << markend_line << '\n';
}

void copy_file(const std::string& path, std::ostream& os) {
  std::ifstream is(path, std::ios::binary);
  if(!is.good()) throw std::runtime_error("can't read '" + path + "'");
  // An empty job is a valid no-hit result. ostream << streambuf would
  // set failbit in this case, conflating no hits with an output error.
  char buffer[65536];
  while(is && os) {
    is.read(buffer, sizeof(buffer));
    if(is.gcount()) os.write(buffer, is.gcount());
  }
  if(is.bad()) throw std::runtime_error("error reading '" + path + "'");
}

[[noreturn]] void exec_lastz(const std::string& exe, const std::vector<std::string>& args) {
  std::vector<char*> argv;
  argv.push_back(const_cast<char*>(exe.c_str()));
  for(const auto& a : args) argv.push_back(const_cast<char*>(a.c_str()));
  argv.push_back(nullptr);
  execv(exe.c_str(), argv.data());
  std::cerr << "lastz-mt: can't execute '" << exe << "': " << strerror(errno) << '\n';
  exit(1);
}

} // namespace

int main(int argc, char* argv[]) {
  lz::run_options ro;
  ro.verbose = 0;
  ro.prog    = "lastz-mt";
  {
    const long n = sysconf(_SC_NPROCESSORS_ONLN);
    ro.threads = n > 0 ? (int)n : 1;
  }
  std::string              exe;
  bool                     exact = false;
  std::vector<std::string> lastz_args; // everything for LASTZ, in order
  for(int i = 1; i < argc; ++i) {
    const std::string a = argv[i];
    auto value = [&](const char* opt) -> std::string {
      const size_t l = strlen(opt);
      if(a.size() > l && a[l] == '=') return a.substr(l + 1);
      if(i + 1 >= argc) { std::cerr << "lastz-mt: missing value for " << opt << '\n'; exit(1); }
      return argv[++i];
    };
    if(a == "-t" || starts_with(a, "--threads")) {
      const std::string v = a == "-t" ? (i + 1 < argc ? std::string(argv[++i]) : std::string()) : value("--threads");
      ro.threads = atoi(v.c_str());
      if(ro.threads < 1) { std::cerr << "lastz-mt: invalid number of threads '" << v << "'\n"; return 1; }
    } else if(starts_with(a, "-t") && a.size() > 2 && isdigit((unsigned char)a[2])) {
      ro.threads = atoi(a.c_str() + 2);
    } else if(starts_with(a, "--mt-jobs")) {
      ro.jobs_per_thread = std::max(1, atoi(value("--mt-jobs").c_str()));
    } else if(starts_with(a, "--tmpdir")) {
      ro.tmpdir = value("--tmpdir");
    } else if(a == "--keep-tmp") {
      ro.keep_tmp = true;
    } else if(a == "--mt-exact") {
      exact = true;
    } else if(starts_with(a, "--lastz=") || a == "--lastz") {
      exe = value("--lastz");
    } else if(a == "--mt-verbose") {
      ro.verbose = 2;
    } else if(a == "--mt-help") {
      usage(std::cout);
      return 0;
    } else if(a == "--mt-version") {
      std::cout << "lastz-mt (MUMmer " << PACKAGE_VERSION << ")\n";
      const std::string e = exe.empty() ? lz::find_executable() : exe;
      if(!e.empty()) std::cout << "LASTZ: " << e << ": " << lz::executable_version(e) << '\n';
      return 0;
    } else {
      lastz_args.push_back(a);
    }
  }
  if(exe.empty()) {
    std::string tried;
    exe = lz::find_executable(&tried);
    if(exe.empty()) {
      std::cerr << "lastz-mt: LASTZ executable not found (tried: " << tried << "). Use --lastz=PATH or MUMMER_LASTZ.\n";
      return 1;
    }
  }

  // Target, query and options
  std::vector<std::string> files, opts;
  for(const auto& a : lastz_args) {
    if(a.size() >= 2 && a[0] == '-' && a[1] == '-') opts.push_back(a);
    else files.push_back(a);
  }
  if(lastz_args.empty()) {
    usage(std::cerr);
    return 1;
  }
  const fmt_info     fmt    = output_format(opts);
  lz::split_policy   policy = lz::classify_options(opts);
  if(exact || fmt.no_target_split) policy.target = false;
  std::string        single_reason;
  if(files.size() != 2) single_reason = "target and query files are required for a parallel run";
  else if(ro.threads <= 1) single_reason = "1 thread";
  else if(fmt.cls == F_UNSUPPORTED) single_reason = "output format '" + fmt.name + "' is not supported in parallel";
  else if(!policy.target && !policy.query && !policy.strand) single_reason = policy.reason;
  for(const auto& f : files)
    if(f == "-" || starts_with(f, "/dev/std")) single_reason = "standard input";
  if(!single_reason.empty()) {
    if(ro.verbose) std::cerr << "lastz-mt: single LASTZ process (" << single_reason << ")\n";
    exec_lastz(exe, lastz_args);
  }
  if(ro.verbose && !policy.reason.empty()) std::cerr << "lastz-mt: " << policy.reason << '\n';

  // Job options: output to the job file, format with the query name
  std::vector<std::string> jopts = opts;
  std::string              user_out;
  for(auto& o : jopts) {
    if(starts_with(o, "--output=")) { user_out = o; o = "--output=@OUT@"; }
    else if(starts_with(o, "--out=")) { user_out = o; o = "--out=@OUT@"; }
  }
  if(!fmt.job_arg.empty()) jopts[fmt.arg_index] = fmt.job_arg;

  try {
    lz::parallel_run run(ro, exe);
    const lz::file_spec tspec = lz::file_spec::parse(files[0]), qspec = lz::file_spec::parse(files[1]);
    run.prepare(tspec, nullptr, qspec, nullptr, policy, false);
    run.run(jopts);
    const std::string msgs = run.job_messages();
    if(!msgs.empty()) std::cerr << msgs;

    std::ofstream outf;
    std::ostream* os = &std::cout;
    if(!user_out.empty()) {
      const std::string path = user_out.substr(user_out.find('=') + 1);
      outf.open(path);
      if(!outf.good()) throw std::runtime_error("can't open output file '" + path + "'");
      os = &outf;
    }
    std::ios::sync_with_stdio(false);
    if(run.jobs.size() == 1) copy_file(run.jobs[0].out, *os);
    else merge(run, fmt, user_out, *os);
    os->flush();
    if(!os->good()) throw std::runtime_error("error writing the output");
  } catch(std::exception& e) {
    std::cerr << "lastz-mt: " << e.what() << '\n';
    return 1;
  }
  return 0;
}

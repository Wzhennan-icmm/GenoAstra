// Parallel execution of LASTZ.
//
// LASTZ is single threaded and keeps its whole state in global variables,
// so it can not be multi-threaded in-process. Instead the work is split at
// sequence boundaries (groups of target sequences x groups of query
// sequences x strands) and the jobs are executed by N worker processes, one
// per thread of the scheduler. The pieces are then merged back in the order
// of a single LASTZ run: for each query sequence, the plus strand then the
// minus strand, each in the order of the target sequences.
//
// LASTZ processes each query sequence and each strand independently: the
// query and strand splits give exactly the output of a single process. The
// target sequences of a single process are concatenated ([multiple]); the
// target chunks keep the positions of the sequences modulo --step (padding)
// so that the same seed positions are used, and the outputs were identical
// in all the tests. The only possible source of differences is the diagonal
// hash of LASTZ (4M entries), whose collisions depend on the absolute
// positions on targets larger than 4 Mbp. Options that use global state
// across sequences disable the corresponding splits (classify_options()).

#ifndef __MUMMER_LASTZ_PARALLEL_HPP__
#define __MUMMER_LASTZ_PARALLEL_HPP__

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace mummer {
namespace lastz {

// Locate the LASTZ executable: $MUMMER_LASTZ, mummer-lastz next to the
// running program (or in ../, ../libexec/mummer), the installation bin
// directory, then mummer-lastz and lastz in the PATH. Returns "" if not
// found; *tried lists the paths tried.
std::string find_executable(std::string* tried = nullptr);
// "lastz (version 1.04.61 released 20260929)" or "" on failure
std::string executable_version(const std::string& exe);

// A LASTZ sequence file specifier: file[action1,action2,...]
struct file_spec {
  std::string              file;
  std::vector<std::string> actions;
  static file_spec parse(const std::string& s);
  std::string str() const;
  bool has(const std::string& action) const;
  void add(const std::string& action);
  void remove(const std::string& action);
  // Name parsing rule of the "nameparse" action: "core" (default),
  // "darkspace", "alnum", or "" if unknown / not reproducible.
  std::string nameparse() const;
};

// Name of the padding sequences (all N) put at the beginning of the target
// chunks when --step > 1
extern const char* const pad_name;

// Name LASTZ gives to a sequence with this FASTA header (without '>'),
// for a name parsing rule (see file_spec::nameparse()).
std::string sequence_name(const std::string& header, const std::string& rule = "core");

// Which splits are exact for a set of LASTZ options
struct split_policy {
  bool        target = true;   // split the target at sequence boundaries
  bool        query  = true;   // split the query at sequence boundaries
  bool        strand = true;   // run the 2 strands separately
  unsigned    step   = 1;      // --step: target chunks are padded to keep the
                               // positions of the sequences modulo the step
  std::string reason;          // why some splits are disabled
};
// Classify the LASTZ options (target and query specifiers excluded)
split_policy classify_options(const std::vector<std::string>& opts);

struct seq_info {
  std::string name;   // name as reported by LASTZ (or token, see side::tokens)
  int64_t     len;
};

// One side (target or query) of the alignment
struct side {
  file_spec             spec;          // original specifier
  bool                  split = false; // split into chunk files
  bool                  tokens = false; // chunk headers replaced by tokens <prefix><index>
  std::vector<seq_info> seqs;          // all the sequences (when parsed)
  std::vector<std::string> ids;        // first word of the FASTA headers (when parsed)
  int64_t               total = 0;
  uint64_t              non_acgtn = 0; // number of non ACGTN characters
  struct group {
    size_t      first, last;           // sequences [first, last)
    int64_t     len;
    std::string spec;                  // LASTZ specifier of the chunk file
  };
  std::vector<group>    groups;
  std::vector<size_t>   group_of;      // group of each sequence
};

// Source of FASTA records: calls f(header without '>', sequence) for each
// record in order. Must be callable several times.
typedef std::function<void(const std::function<void(const std::string&, const std::string&)>&)> record_source;
record_source file_source(const std::string& path); // FASTA, optionally gzipped

struct job {
  size_t      tg, qg;     // target group, query group
  int         strand;     // 0: as specified by the options, 1: plus, 2: minus
  double      cost;
  std::string out, err;   // output files
  int         status = -1;
};

struct run_options {
  int         threads         = 1;
  int         jobs_per_thread = 3;    // target number of jobs per thread
  std::string tmpdir;                 // parent of the work directory ("": $TMPDIR or /tmp)
  bool        keep_tmp        = false;
  int         verbose         = 1;
  std::string prog            = "lastz-mt"; // for the messages
};

class parallel_run {
public:
  parallel_run(const run_options& o, const std::string& exe);
  ~parallel_run();
  parallel_run(const parallel_run&) = delete;
  parallel_run& operator=(const parallel_run&) = delete;

  // Prepare the target and query: when allowed by the policy (and if more
  // than one thread), parse the records and write the chunk files. With
  // 'tokens', the chunk headers are replaced by T<index> / Q<index> (the
  // records must then come from sources, always split).
  void prepare(const file_spec& target, const record_source* tsrc,
               const file_spec& query, const record_source* qsrc,
               const split_policy& policy, bool tokens);

  // Run all the jobs: the LASTZ command line of a job is
  //   exe <target chunk> <query chunk> <opts...> [--strand=plus|minus]
  // where '@OUT@' in an option is replaced by the job output file (if no
  // option contains @OUT@, the standard output is redirected to it).
  // Throws on failure.
  void run(const std::vector<std::string>& opts);

  // Command line of a job (for the messages and the merge)
  std::vector<std::string> command(const job& j, const std::vector<std::string>& opts) const;

  side                     T, Q;
  int                      nstrands = 1;
  std::vector<job>         jobs;       // index: (tg * nq + qg) * nstrands + strand index
  const job& get(size_t tg, size_t qg, int s) const {
    return jobs[(tg * Q.groups.size() + qg) * nstrands + s];
  }
  const std::string& workdir() const { return workdir_; }
  const std::string& exe() const { return exe_; }
  const run_options& options() const { return opts_; }
  // Unique stderr lines of the jobs, in order of first appearance
  std::string job_messages() const;

private:
  void plan_groups(side& S, size_t ngroups, bool target, const std::string& prefix,
                   const record_source* src, unsigned step);
  std::string new_file(const std::string& name);

  run_options              opts_;
  std::string              exe_;
  std::string              workdir_;
  std::vector<std::string> files_;
};

} // namespace lastz
} // namespace mummer

#endif // __MUMMER_LASTZ_PARALLEL_HPP__

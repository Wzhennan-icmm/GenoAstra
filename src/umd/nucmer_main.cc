#include <iostream>
#include <fstream>
#include <climits>
#include <cmath>
#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif
#include <cstdlib>
#include <thread>
#include <memory>
#include <mummer/nucmer.hpp>
#include <src/umd/nucmer_cmdline.hpp>
#include <thread_pipe.hpp>
#include <sstream>
#include <mummer/gpu/gpu_backend.hpp>
#include <mummer/alt_aligners.hpp>
#include <cerrno>
#include <cstring>
#include <unistd.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <map>
#include <mutex>
#include <iomanip>
#include <algorithm>

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#undef _OPENMP
#ifdef _OPENMP
#include <omp.h>
#endif

struct getrealpath {
  const char *path, *res;
  getrealpath(const char* p) : path(p), res(realpath(p, nullptr)) { }
  ~getrealpath() { free((void*)res); }
  operator const char*() const { return res ? res : path; }
};

typedef std::vector<const char*>::const_iterator         path_iterator;
typedef jellyfish::stream_manager<path_iterator>         stream_manager;
typedef jellyfish::whole_sequence_parser<stream_manager> sequence_parser;

// Output in the order of the query file: the text of each query sequence is handed over when the sequence is
// done, and written when all the sequences before it have been. Sequences done early wait in memory, beyond a limit
// in a temporary file. The output is then the same, byte for byte, for any number of threads and of GPUs.
class ordered_output {
  std::ostream&                                       m_os;
  const size_t                                        m_limit;
  const std::string                                   m_spill_path;
  std::mutex                                          m_mtx;
  uint64_t                                            m_next = 0;
  std::map<uint64_t, std::string>                     m_mem;
  size_t                                              m_mem_bytes = 0, m_peak_bytes = 0;
  std::fstream                                        m_spill;
  std::map<uint64_t, std::pair<uint64_t, uint64_t>>   m_spilled;   // index -> offset, length
  uint64_t                                            m_spill_end = 0;
  bool                                                m_error = false;

  void drain() {
    while(true) {
      if(!m_mem.empty() && m_mem.begin()->first == m_next) {
        auto it = m_mem.begin();
        m_os.write(it->second.data(), it->second.size());
        m_mem_bytes -= it->second.size();
        m_mem.erase(it);
        ++m_next;
        continue;
      }
      auto st = m_spilled.find(m_next);
      if(st != m_spilled.end()) {
        std::string buf(st->second.second, '\0');
        m_spill.seekg(st->second.first);
        m_spill.read(&buf[0], buf.size());
        if(!m_spill.good()) m_error = true;
        m_os.write(buf.data(), buf.size());
        m_spilled.erase(st);
        ++m_next;
        continue;
      }
      break;
    }
  }

public:
  ordered_output(std::ostream& os, std::string spill_path, size_t limit)
    : m_os(os), m_limit(limit), m_spill_path(std::move(spill_path)) { }
  ~ordered_output() {
    if(m_spill.is_open()) {
      m_spill.close();
      unlink(m_spill_path.c_str());
    }
  }
  void put(uint64_t index, const std::string& text) {
    std::lock_guard<std::mutex> lk(m_mtx);
    if(index == m_next) {
      m_os.write(text.data(), text.size());
      ++m_next;
      drain();
      return;
    }
    if(m_mem_bytes + text.size() <= m_limit) {
      m_mem_bytes += text.size();
      m_peak_bytes = std::max(m_peak_bytes, m_mem_bytes);
      m_mem.emplace(index, text);
      return;
    }
    if(!m_spill.is_open()) {
      m_spill.open(m_spill_path, std::ios::in | std::ios::out | std::ios::trunc | std::ios::binary);
      if(!m_spill.is_open()) { m_error = true; return; }
    }
    m_spill.seekp(m_spill_end);
    m_spill.write(text.data(), text.size());
    if(!m_spill.good()) m_error = true;
    m_spilled[index] = { m_spill_end, text.size() };
    m_spill_end += text.size();
  }
  // At the end: everything must have been written
  bool finish() {
    std::lock_guard<std::mutex> lk(m_mtx);
    drain();
    return !m_error && m_mem.empty() && m_spilled.empty();
  }
  size_t   peak_bytes() const { return m_peak_bytes; }
  uint64_t spilled_bytes() const { return m_spill_end; }
};

void query_thread(mummer::nucmer::FileAligner* aligner, sequence_parser* parser,
                  thread_pipe::ostream_buffered* printer, ordered_output* ordered, const nucmer_cmdline* args) {
  const bool sam = args->sam_short_given || args->sam_long_given;
  if(ordered) {
    std::ostringstream buf;
    auto print_function = [&](std::vector<mummer::postnuc::Alignment>&& als,
                              const mummer::nucmer::FastaRecordPtr& Af, const mummer::nucmer::FastaRecordSeq& Bf) {
      if(!sam)
        mummer::postnuc::printDeltaAlignments(als, Af.Id(), Af.len(), Bf.Id(), Bf.len(), buf, args->minalign_arg);
      else
        mummer::postnuc::printSAMAlignments(als, Af, Bf, buf, args->sam_long_given, args->minalign_arg);
    };
    auto record_done = [&](uint64_t index) {
      ordered->put(index, buf.str());
      buf.str(std::string());
      buf.clear();
    };
    aligner->thread_align_file(*parser, print_function, record_done);
    return;
  }
  auto output_it = printer->begin();

  auto print_function = [&](std::vector<mummer::postnuc::Alignment>&& als,
                            const mummer::nucmer::FastaRecordPtr& Af, const mummer::nucmer::FastaRecordSeq& Bf) {
    assert(Af.Id()[strlen(Af.Id()) - 1] != ' ');
    assert(Bf.Id().back() != ' ');
    if(!sam)
      mummer::postnuc::printDeltaAlignments(als, Af.Id(), Af.len(), Bf.Id(), Bf.len(), *output_it, args->minalign_arg);
    else
      mummer::postnuc::printSAMAlignments(als, Af, Bf, *output_it, args->sam_long_given, args->minalign_arg);
    if(output_it->tellp() > 1024)
      ++output_it;
  };
  aligner->thread_align_file(*parser, print_function);
  output_it.done();
}

void query_long(mummer::nucmer::FileAligner* aligner, sequence_parser* parser,
                thread_pipe::ostream_buffered* printer, const nucmer_cmdline* args) {
  auto output_it = printer->begin();
  auto print_function = [&](std::vector<mummer::postnuc::Alignment>&& als,
                            const mummer::nucmer::FastaRecordPtr& Af, const mummer::nucmer::FastaRecordSeq& Bf) {
    mummer::postnuc::printDeltaAlignments(als, Af.Id(), Af.len(), Bf.Id(), Bf.len(), *output_it, args->minalign_arg);
    if(output_it->tellp() > 1024)
      ++output_it;
  };

  while(true) {
    sequence_parser::job j(*parser);
    if(j.is_empty()) break;
    for(size_t i = 0; i < j->nb_filled; ++i) {
      mummer::nucmer::FastaRecordSeq Query(j->data[i].seq.c_str(), j->data[i].seq.length(), j->data[i].header.c_str());
      aligner->align_long_sequences(Query, print_function);
    }
  }
  output_it.done();
}

// Build the GPU options from the command line
static mummer::gpu::options gpu_options(const nucmer_cmdline& args) {
  mummer::gpu::options g;
  if(args.gpu_devices_given) {
    std::istringstream is(args.gpu_devices_arg);
    std::string tok;
    while(std::getline(is, tok, ',')) {
      if(tok.empty()) continue;
      char* end;
      const long id = strtol(tok.c_str(), &end, 10);
      if(*end != '\0' || id < 0)
        nucmer_cmdline::error() << "Invalid GPU device id '" << tok << "'";
      g.devices.push_back((int)id);
    }
  }
  g.match        = !args.gpu_no_match_flag;
  g.extend       = !args.gpu_no_extend_flag;
  g.speculate    = !args.gpu_no_speculate_flag;
  g.chunk        = args.gpu_chunk_arg;
  g.dp_min_cells = args.gpu_min_cells_arg;
  g.dp_threads   = args.gpu_dp_threads_arg;
  g.check        = args.gpu_check_flag;
  g.emulate      = args.gpu_emulate_flag;
  g.max_kernel_ms = args.gpu_kernel_ms_arg;
  const std::string k = args.gpu_dp_kernel_arg, r = args.gpu_route_arg, s = args.gpu_schedule_arg;
  if(k == "v0") g.dp_kernel = 0;
  else if(k == "v1") g.dp_kernel = 1;
  else if(k == "v2") g.dp_kernel = 2;
  else nucmer_cmdline::error() << "--gpu-dp-kernel: v0, v1 or v2, not '" << k << "'";
  if(r == "gpu") g.route = 0;
  else if(r == "cpu") g.route = 1;
  else if(r == "auto") g.route = 2;
  else nucmer_cmdline::error() << "--gpu-route: gpu, cpu or auto, not '" << r << "'";
  if(s == "count") g.schedule = 0;
  else if(s == "work") g.schedule = 1;
  else nucmer_cmdline::error() << "--gpu-schedule: count or work, not '" << s << "'";
  if(args.profile_given) g.profile = args.profile_arg;
  return g;
}

// Summary of the per sequence timing (stderr and PREFIX.summary.txt): the sequences that took longest, and how
static std::string records_summary(const std::vector<mummer::nucmer::record_profile>& recs, double run_s) {
  std::ostringstream os;
  if(recs.empty()) return os.str();
  std::vector<const mummer::nucmer::record_profile*> by_time;
  double last_end = 0;
  for(const auto& r : recs) { by_time.push_back(&r); last_end = std::max(last_end, r.t_end); }
  std::sort(by_time.begin(), by_time.end(), [](const mummer::nucmer::record_profile* a, const mummer::nucmer::record_profile* b) {
      return a->t_end - a->t_start > b->t_end - b->t_start; });
  os << std::fixed << std::setprecision(1);
  os << "nucmer profile: " << recs.size() << " query sequences, alignment threads busy until " << last_end
     << " s (run " << run_s << " s); longest sequences:\n";
  for(size_t k = 0; k < by_time.size() && k < 3; ++k) {
    const auto& r = *by_time[k];
    const double gw = r.gpu.gpu_wait_ns * 1e-9, rc = r.gpu.route_cpu_ns * 1e-9, cd = r.cpu_dp.ns * 1e-9;
    os << "nucmer profile:   " << r.name << " (" << r.length << " bp, thread " << r.thread << "): "
       << r.t_end - r.t_start << " s from " << r.t_start << " s; matching " << r.match_fwd + r.match_rev
       << " s, clustering " << r.cluster_fwd + r.cluster_rev << " s, batches " << r.speculate
       << " s, extension " << r.extend << " s (on-demand GPU waits " << gw << " s for " << r.gpu.gpu_jobs
       << ", CPU by router " << rc << " s for " << r.gpu.route_cpu << ", CPU alignments " << cd << " s for "
       << r.cpu_dp.calls << ", other " << std::max(0.0, r.extend - gw - rc - cd) << " s)\n";
  }
  return os.str();
}

static bool write_records(const std::string& path, const std::vector<mummer::nucmer::record_profile>& recs) {
  std::ofstream f(path);
  f << "#index\tname\tlength\tthread\tstart_s\tend_s\ttotal_s\tmatch_fwd_s\tcluster_fwd_s\tmatch_rev_s"
       "\tcluster_rev_s\tmatch_device_s\tmatch_host_s\tupload_s\tbatches_s\textend_s\tondemand_gpu_wait_s"
       "\tondemand_gpu\trouter_cpu_s\trouter_cpu\tcpu_align_s\tcpu_align\tsmall_cpu\tbatch_jobs\tbatch_hits"
       "\textend_other_s\tmatches_fwd\tmatches_rev\talignments\n";
  f << std::fixed << std::setprecision(4);
  for(const auto& r : recs) {
    const double gw = r.gpu.gpu_wait_ns * 1e-9, rc = r.gpu.route_cpu_ns * 1e-9, cd = r.cpu_dp.ns * 1e-9;
    f << r.index << '\t' << r.name << '\t' << r.length << '\t' << r.thread << '\t' << r.t_start << '\t' << r.t_end
      << '\t' << r.t_end - r.t_start << '\t' << r.match_fwd << '\t' << r.cluster_fwd << '\t' << r.match_rev << '\t'
      << r.cluster_rev << '\t' << r.gpu.match_ns * 1e-9 << '\t' << r.gpu.replay_ns * 1e-9 << '\t' << r.upload
      << '\t' << r.speculate << '\t' << r.extend << '\t' << gw << '\t' << r.gpu.gpu_jobs << '\t' << rc << '\t'
      << r.gpu.route_cpu << '\t' << cd << '\t' << r.cpu_dp.calls << '\t' << r.gpu.small_cpu << '\t'
      << r.gpu.spec_jobs << '\t' << r.gpu.spec_hits << '\t' << std::max(0.0, r.extend - gw - rc - cd) << '\t'
      << r.matches_fwd << '\t' << r.matches_rev << '\t' << r.alignments << '\n';
  }
  return f.good();
}

// Multi-genome mode: all the pairs of genomes are aligned and the synteny
// plots are drawn by mumsyn (scripts/mumsyn.py), which runs this nucmer for
// each pair. The nucmer options are passed on.
static std::vector<std::string> split_opts(const std::string& s) {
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

static std::string find_mumsyn() {
  std::vector<std::string> cands;
  if(const char* e = getenv("MUMMER_MUMSYN")) cands.push_back(e);
  char buf[PATH_MAX + 1];
#ifdef __APPLE__
  uint32_t bsize = sizeof(buf);
  char     raw[PATH_MAX + 1];
  const ssize_t n = (_NSGetExecutablePath(raw, &bsize) == 0 && realpath(raw, buf)) ? (ssize_t)strlen(buf) : -1;
#else
  const ssize_t n = readlink("/proc/self/exe", buf, PATH_MAX);
#endif
  if(n > 0) {
    buf[n] = '\0';
    std::string d(buf);
    d = d.substr(0, d.find_last_of('/'));
    cands.push_back(d + "/mumsyn");
    cands.push_back(d + "/../mumsyn"); // libtool build tree (.libs/)
  }
#ifdef MUMMER_BINDIR
  cands.push_back(std::string(MUMMER_BINDIR) + "/mumsyn");
#endif
  if(const char* path = getenv("PATH")) {
    std::stringstream ps(path);
    std::string       dir;
    while(std::getline(ps, dir, ':'))
      if(!dir.empty()) cands.push_back(dir + "/mumsyn");
  }
  for(const auto& c : cands) {
    struct stat st;
    if(stat(c.c_str(), &st) == 0 && S_ISREG(st.st_mode) && access(c.c_str(), X_OK) == 0) return c;
  }
  return std::string();
}


// Options of the multi-genome mode passed on to mumsyn as they are
#define MULTI_STR_OPTS(X)                                                \
  X(minimap2_preset, "--minimap2-preset") X(winnowmap2_preset, "--winnowmap2-preset") \
  X(lastz_preset, "--lastz-preset") X(minimap2_opts, "--minimap2-opts")  \
  X(winnowmap2_opts, "--winnowmap2-opts") X(lastz_opts, "--lastz-opts")  \
  X(min_identity, "--min-identity") X(min_aln_len, "--min-aln-len")      \
  X(block_gap, "--block-gap") X(min_block, "--min-block")                \
  X(min_block_alns, "--min-block-alns") X(order, "--order")              \
  X(max_chroms, "--max-chroms") X(min_chrom_len, "--min-chrom-len")      \
  X(min_chrom_frac, "--min-chrom-frac") X(sort_chroms, "--sort-chroms")  \
  X(reorder, "--reorder") X(orient, "--orient") X(color_by, "--color-by") \
  X(title, "--title") X(width, "--width") X(track_gap, "--track-gap")    \
  X(chrom_gap, "--chrom-gap") X(ribbon_opacity, "--ribbon-opacity")      \
  X(dot_size, "--dot-size") X(dot_line, "--dot-line") X(formats, "--formats") \
  X(tree_ref, "--tree-ref") X(seed, "--seed") X(max_n_frac, "--max-n-frac") X(locus_min_gap, "--locus-min-gap") \
  X(tree_msa, "--tree-msa") X(mafft, "--mafft") X(mafft_opts, "--mafft-opts") \
  X(iqtree, "--iqtree") X(iqtree_model, "--iqtree-model") X(bootstrap, "--bootstrap") \
  X(outgroup, "--outgroup") X(iqtree_opts, "--iqtree-opts")             \
  X(tree_methods, "--tree-methods") X(genetree_model, "--genetree-model") \
  X(genetree_opts, "--genetree-opts") X(astral, "--astral") X(astral_opts, "--astral-opts") \
  X(bpp, "--bpp") X(bpp_mode, "--bpp-mode") X(bpp_loci, "--bpp-loci")   \
  X(bpp_burnin, "--bpp-burnin") X(bpp_sampfreq, "--bpp-sampfreq")        \
  X(bpp_nsample, "--bpp-nsample") X(bpp_runs, "--bpp-runs")              \
  X(bpp_thetaprior, "--bpp-thetaprior") X(bpp_tauprior, "--bpp-tauprior") \
  X(bpp_model, "--bpp-model") X(bpp_opts, "--bpp-opts") X(bpp_tree, "--bpp-tree") \
  X(bpp_rate, "--bpp-rate") X(gen_time, "--gen-time") X(species_map, "--species-map") \
  X(busco_lineage, "--busco-lineage") X(busco_results, "--busco-results") X(busco, "--busco") \
  X(busco_opts, "--busco-opts") X(busco_download_path, "--busco-download-path")  \
  X(busco_jobs, "--busco-jobs") X(busco_min_overlap, "--busco-min-overlap") \
  X(diff_samples, "--diff-samples") X(diff_tolerance, "--diff-tolerance")     \
  X(diff_window, "--diff-window") X(diff_bootstrap, "--diff-bootstrap")       \
  X(diff_bp_tolerance, "--diff-bp-tolerance") X(diff_seed, "--diff-seed")     \
  X(diff_delta, "--diff-delta") X(gff, "--gff") X(repeats, "--repeats") X(miniprot, "--miniprot")
#define MULTI_FLAG_OPTS(X) \
  X(same_scale, "--same-scale") X(dot_aspect, "--dot-aspect") X(tree_partition, "--tree-partition") X(strict_loci, "--strict-loci") \
  X(busco_offline, "--busco-offline") X(busco_force, "--busco-force") X(no_diff, "--no-diff") \
  X(unique, "--unique") X(no_protein_check, "--no-protein-check") X(no_denovo_repeats, "--no-denovo-repeats")
#define MULTI_LIST_OPTS(X) X(chroms, "--chroms") X(highlight, "--highlight")

static bool multi_options_given(const nucmer_cmdline& args) {
  bool g = false;
#define GIVEN_STR(f, o) g = g || args.f##_given;
#define GIVEN_FLAG(f, o) g = g || args.f##_flag;
#define GIVEN_LIST(f, o) g = g || !args.f##_arg.empty();
  MULTI_STR_OPTS(GIVEN_STR) MULTI_FLAG_OPTS(GIVEN_FLAG) MULTI_LIST_OPTS(GIVEN_LIST)
  return g;
}

[[noreturn]] static void multi_genome_mode(const nucmer_cmdline& args) {
  // Options that make no sense with several pairs
  if(args.delta_given || args.sam_short_given || args.sam_long_given || args.paf_given || args.save_given ||
     args.load_given || args.wm_kmers_given)
    nucmer_cmdline::error() << "--delta, --sam-short, --sam-long, --paf, --save, --load and --wm-kmers are not "
                               "supported in multi-genome mode (the output is in the directory -p)";
  const std::string pairs = args.pairs_arg;
  if(pairs != "all" && pairs != "adjacent" && pairs != "ref")
    nucmer_cmdline::error() << "--pairs must be all, adjacent or ref";
  const std::string filter = args.filter_arg;
  if(filter != "1" && filter != "m" && filter != "r" && filter != "q" && filter != "g" && filter != "none")
    nucmer_cmdline::error() << "--filter must be 1, m, r, q, g or none";
  const std::string mumsyn = find_mumsyn();
  if(mumsyn.empty())
    nucmer_cmdline::error() << "multi-genome mode: the mumsyn program was not found (set MUMMER_MUMSYN)";

  // --aligner and --chain may list several engines / modules (or all):
  // mumsyn checks the names
  const std::string aligner = args.aligner_arg;
  const unsigned jobs    = std::max(1u, (unsigned)args.pair_jobs_arg);
  unsigned       threads = args.threads_given ? args.threads_arg
    : std::max(1u, std::thread::hardware_concurrency() / jobs);

  std::vector<std::string> cmd = { mumsyn, "run", "-o", args.prefix_given ? std::string(args.prefix_arg) : std::string("synteny"),
                                   "--aligner", aligner, "-t", std::to_string(threads), "-j", std::to_string(jobs),
                                   "--pairs", pairs, "--filter", filter };
  if(args.preset_given) { cmd.push_back("--preset"); cmd.push_back(args.preset_arg); }
  if(args.lastz_repeat_given) { cmd.push_back("--lastz-repeat"); cmd.push_back(args.lastz_repeat_arg); }
  if(args.engine_opts_given) { cmd.push_back("--engine-opts"); cmd.push_back(args.engine_opts_arg); }
  if(args.tmpdir_given) { cmd.push_back("--tmpdir"); cmd.push_back(args.tmpdir_arg); }
  if(args.gpu_flag) cmd.push_back("--gpu");
  if(args.gpu_devices_given) { cmd.push_back("--gpu-devices"); cmd.push_back(args.gpu_devices_arg); }
  if(args.chain_given) { cmd.push_back("--chain"); cmd.push_back(args.chain_arg); }
  if(args.genome_list_given) { cmd.push_back("-g"); cmd.push_back(args.genome_list_arg); }
  if(args.genome_dir_given) { cmd.push_back("--genome-dir"); cmd.push_back(args.genome_dir_arg); }

  // Other nucmer options, for each pair: of the mummer engine, and of the
  // minimap2 / winnowmap2 / lastz engines
  std::ostringstream na, aa;
  auto flag = [&](bool f, const char* o) { if(f) na << ' ' << o; };
  auto val  = [&](bool g, const char* o, const std::string& v) { if(g) na << ' ' << o << ' ' << v; };
  flag(args.mum_flag, "--mum");
  flag(args.maxmatch_flag, "--maxmatch");
  val(args.breaklen_given, "-b", std::to_string(args.breaklen_arg));
  val(args.mincluster_given, "-c", std::to_string(args.mincluster_arg));
  val(args.diagdiff_given, "-D", std::to_string(args.diagdiff_arg));
  val(args.diagfactor_given, "-d", std::to_string(args.diagfactor_arg));
  flag(args.noextend_flag, "--noextend");
  flag(args.forward_flag, "-f");
  val(args.maxgap_given, "-g", std::to_string(args.maxgap_arg));
  val(args.minmatch_given, "-l", std::to_string(args.minmatch_arg));
  val(args.minalign_given, "-L", std::to_string(args.minalign_arg));
  if(args.minalign_given) aa << " -L " << args.minalign_arg;
  flag(args.nooptimize_flag, "--nooptimize");
  flag(args.reverse_flag, "-r");
  flag(args.nosimplify_flag, "--nosimplify");
  val(args.batch_given, "--batch", std::to_string(args.batch_arg));
  if(args.primary_only_flag) aa << " --primary-only";
  if(args.wm_kmer_frac_given) aa << " --wm-kmer-frac " << args.wm_kmer_frac_arg;
  val(args.chain_max_gap_given, "--chain-max-gap", std::to_string(args.chain_max_gap_arg));
  val(args.chain_bw_given, "--chain-bw", std::to_string(args.chain_bw_arg));
  val(args.chain_gap_scale_given, "--chain-gap-scale", std::to_string(args.chain_gap_scale_arg));
  flag(args.gpu_no_match_flag, "--gpu-no-match");
  flag(args.gpu_no_extend_flag, "--gpu-no-extend");
  flag(args.gpu_no_speculate_flag, "--gpu-no-speculate");
  val(args.gpu_chunk_given, "--gpu-chunk", std::to_string(args.gpu_chunk_arg));
  val(args.gpu_min_cells_given, "--gpu-min-cells", std::to_string(args.gpu_min_cells_arg));
  val(args.gpu_dp_threads_given, "--gpu-dp-threads", std::to_string(args.gpu_dp_threads_arg));
  val(args.gpu_kernel_ms_given, "--gpu-kernel-ms", std::to_string(args.gpu_kernel_ms_arg));
  flag(args.gpu_stats_flag, "--gpu-stats");
  flag(args.gpu_check_flag, "--gpu-check");
  flag(args.gpu_emulate_flag, "--gpu-emulate");
  flag(args.banded_flag, "--banded");
  flag(args.large_flag, "--large");
  flag(args.genome_flag, "-G");
  val(args.max_chunk_given, "-M", std::to_string(args.max_chunk_arg));
  if(!na.str().empty()) { cmd.push_back("--nucmer-args"); cmd.push_back(na.str().substr(1)); }
  if(!aa.str().empty()) { cmd.push_back("--alt-args"); cmd.push_back(aa.str().substr(1)); }
#define PASS_STR(f, o) if(args.f##_given) { cmd.push_back(o); cmd.push_back(args.f##_arg); }
#define PASS_FLAG(f, o) if(args.f##_flag) cmd.push_back(o);
#define PASS_LIST(f, o) for(const char* v : args.f##_arg) { cmd.push_back(o); cmd.push_back(v); }
  MULTI_STR_OPTS(PASS_STR) MULTI_FLAG_OPTS(PASS_FLAG) MULTI_LIST_OPTS(PASS_LIST)
  if(args.loci_arg > 0) {
    cmd.push_back("--loci"); cmd.push_back(std::to_string(args.loci_arg));
    cmd.push_back("--locus-len"); cmd.push_back(std::to_string(args.locus_len_arg));
  } else if(args.locus_len_given || args.tree_opts_given) {
    nucmer_cmdline::error() << "--locus-len and --tree-opts require --loci NUM (number of loci of the species tree)";
  }
  if(args.tree_opts_given)
    for(const auto& o : split_opts(args.tree_opts_arg)) cmd.push_back(o);
  if(args.plot_opts_given)
    for(const auto& o : split_opts(args.plot_opts_arg)) cmd.push_back(o);
  if(args.dotplot_opts_given)
    for(const auto& o : split_opts(args.dotplot_opts_arg)) cmd.push_back(o);
  for(const char* g : args.seqs_arg) cmd.push_back(g);

  std::cerr << "nucmer: multi-genome mode:";
  for(size_t i = 1; i < cmd.size(); ++i) std::cerr << ' ' << cmd[i];
  std::cerr << '\n';
  std::vector<char*> argv;
  for(auto& a : cmd) argv.push_back(const_cast<char*>(a.c_str()));
  argv.push_back(nullptr);
  execv(mumsyn.c_str(), argv.data());
  nucmer_cmdline::error() << "Can't execute '" << mumsyn << "' (python3 is required): " << strerror(errno);
  exit(1);
}

// Pairwise mode, --dotplot: mumsyn dotplot DELTA -p PREFIX.dotplot [--dotplot-opts]
static int draw_dotplot(const nucmer_cmdline& args, const std::string& delta) {
  const std::string mumsyn = find_mumsyn();
  if(mumsyn.empty()) {
    std::cerr << "nucmer: --dotplot: the mumsyn program was not found (set MUMMER_MUMSYN); the alignments are in "
              << delta << '\n';
    return 1;
  }
  std::vector<std::string> cmd = { mumsyn, "dotplot", delta, "-p", std::string(args.prefix_arg) + ".dotplot" };
  if(args.dotplot_opts_given)
    for(const auto& o : split_opts(args.dotplot_opts_arg)) cmd.push_back(o);
  std::vector<char*> argv;
  for(auto& a : cmd) argv.push_back(const_cast<char*>(a.c_str()));
  argv.push_back(nullptr);
  std::cout.flush();
  const pid_t pid = fork();
  if(pid < 0) {
    std::cerr << "nucmer: --dotplot: fork failed: " << strerror(errno) << '\n';
    return 1;
  }
  if(pid == 0) {
    execv(mumsyn.c_str(), argv.data());
    std::cerr << "nucmer: can't execute '" << mumsyn << "' (python3 is required): " << strerror(errno) << '\n';
    _exit(127);
  }
  int status = 0;
  while(waitpid(pid, &status, 0) < 0 && errno == EINTR) {}
  if(!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
    std::cerr << "nucmer: the dot plot failed; the alignments are in " << delta << '\n';
    return 1;
  }
  return 0;
}

int main(int argc, char *argv[]) {
  std::ios::sync_with_stdio(false);
  std::string cmdline(argv[0]); // Save command line
  for(int i = 1; i < argc; ++i) {
    cmdline += " ";
    cmdline += argv[i];
  }

  nucmer_cmdline args(argc, argv);
  if(args.multi_flag || args.genome_list_given || args.genome_dir_given)
    multi_genome_mode(args);
  if(args.pairs_given || args.pair_jobs_given || args.filter_given || args.plot_opts_given || args.loci_given ||
     args.locus_len_given || args.tree_opts_given || multi_options_given(args))
    nucmer_cmdline::error() << "--pairs, --pair-jobs, --filter, the plot options (--order, --orient, --color-by, ...), "
                               "the species tree options (--loci, --outgroup, ...) and the per-engine options "
                               "(--lastz-opts, ...) are options of the multi-genome mode (--multi)";
  if(args.gpu_info_flag) {               // for the installer and the graphical interface
    std::cout << mummer::gpu::backend::info();
    return 0;
  }
  if(args.features_flag) {               // for the graphical interface (mumsyn-gui) and the run records of mumsyn
    std::cout << "engines: mummer lastz" << (mummer::alt::available() ? " minimap2 winnowmap2" : "") << '\n'
              << "gpu: " << (mummer::gpu::backend::has_cuda() ? "cuda" : "no") << '\n'
              << "minimap2: " << mummer::alt::mm2_version() << '\n'
              << "winnowmap2: " << mummer::alt::wm2_version() << '\n'
              << "version: " << PACKAGE_VERSION << '\n'
#if defined(__clang__)
              << "compiler: clang " << __clang_version__ << '\n'
#elif defined(__GNUC__)
              << "compiler: gcc " << __VERSION__ << '\n'
#endif
              << "openmp: "
#ifdef _OPENMP
              << _OPENMP
#else
              << "no"
#endif
              << '\n';
    return 0;
  }
  if(args.seqs_arg.empty())
    nucmer_cmdline::error() << "Requires at least 1 argument (the reference)";
  if(args.dotplot_opts_given && !args.dotplot_flag)
    nucmer_cmdline::error() << "--dotplot-opts requires --dotplot (pairwise mode)";
  if(args.dotplot_flag && (args.seqs_arg.size() < 2 || args.sam_short_given || args.sam_long_given))
    nucmer_cmdline::error() << "--dotplot requires a query sequence file and the delta output (not --sam-short / --sam-long)";
  const char* const              ref_arg = args.seqs_arg[0];
  const std::vector<const char*> qry_arg(args.seqs_arg.begin() + 1, args.seqs_arg.end());
  mummer::nucmer::Options opts;
  opts.breaklen(args.breaklen_arg)
    .mincluster(args.mincluster_arg)
    .diagdiff(args.diagdiff_arg)
    .diagfactor(args.diagfactor_arg)
    .maxgap(args.maxgap_arg)
    .minmatch(args.minmatch_arg);
  if(args.noextend_flag) opts.noextend();
  if(args.nooptimize_flag) opts.nooptimize();
  if(args.nosimplify_flag) opts.nosimplify();
  if(args.forward_flag) opts.forward();
  if(args.reverse_flag) opts.reverse();
  if(args.mum_flag) opts.mum();
  if(args.maxmatch_flag) opts.maxmatch();

  // Collinearity module
  {
    const std::string c = args.chain_arg;
    auto& ch = opts.chain;
    if(c == "mgaps") ch.type = mummer::alt::CHAIN_MGAPS;
    else if(c == "minimap2" || c == "mm2") ch.type = mummer::alt::CHAIN_MM2_DP;
    else if(c == "minimap2-rmq" || c == "mm2-rmq") ch.type = mummer::alt::CHAIN_MM2_RMQ;
    else if(c == "winnowmap2" || c == "wm2") ch.type = mummer::alt::CHAIN_WM2_DP;
    else nucmer_cmdline::error() << "Unknown --chain '" << c << "' (mgaps, minimap2, minimap2-rmq or winnowmap2)";
    if(ch.type != mummer::alt::CHAIN_MGAPS && !mummer::alt::available())
      nucmer_cmdline::error() << "--chain " << c << ": nucmer was compiled without the minimap2 / Winnowmap2 modules";
    ch.max_gap   = args.chain_max_gap_arg;
    ch.bw        = args.chain_bw_arg;
    ch.min_score = args.mincluster_arg;
    ch.seed_len  = args.minmatch_arg;
    ch.gap_scale = args.chain_gap_scale_given ? args.chain_gap_scale_arg
      : (ch.type == mummer::alt::CHAIN_WM2_DP ? 1.0 : 0.8);
  }

  // Alternative alignment engine
  const std::string aligner_name = args.aligner_arg;
  mummer::alt::options alt_opts;
  bool use_alt = false;
  if(aligner_name == "minimap2" || aligner_name == "mm2") {
    use_alt = true; alt_opts.engine = mummer::alt::MINIMAP2;
  } else if(aligner_name == "winnowmap2" || aligner_name == "winnowmap" || aligner_name == "wm2") {
    use_alt = true; alt_opts.engine = mummer::alt::WINNOWMAP2;
  } else if(aligner_name == "lastz") {
    use_alt = true; alt_opts.engine = mummer::alt::LASTZ;
  } else if(aligner_name != "mummer" && aligner_name != "nucmer") {
    nucmer_cmdline::error() << "Unknown --aligner '" << aligner_name << "' (mummer, minimap2, winnowmap2 or lastz)";
  }
  const bool lastz = use_alt && alt_opts.engine == mummer::alt::LASTZ;
  if(args.lastz_repeat_given && !lastz)
    nucmer_cmdline::error() << "--lastz-repeat requires --aligner lastz";
  if(use_alt) {
    std::string lz_tried;
    if(!lastz && !mummer::alt::available())
      nucmer_cmdline::error() << "--aligner " << aligner_name << ": nucmer was compiled without the minimap2 / Winnowmap2 modules";
    if(lastz && !mummer::alt::lastz_available(nullptr, &lz_tried))
      nucmer_cmdline::error() << "--aligner lastz: the LASTZ executable (mummer-lastz) was not found. Set MUMMER_LASTZ "
                              << "to the path of a LASTZ executable (tried: " << lz_tried << ')';
    if(qry_arg.size() != 1)
      nucmer_cmdline::error() << "--aligner " << aligner_name << " requires exactly one query file";
    if(args.save_given || args.load_given || args.batch_given || args.genome_flag)
      nucmer_cmdline::error() << "--aligner " << aligner_name << " is not compatible with --save, --load, --batch and -G";
    if(args.gpu_flag)
      std::cerr << "Warning: --gpu is ignored with --aligner " << aligner_name << " (CPU engine)\n";
    if(args.mum_flag || args.maxmatch_flag || args.chain_given)
      std::cerr << "Warning: --mum, --maxmatch and --chain apply to --aligner mummer only\n";
    alt_opts.preset        = lastz && !args.preset_given ? std::string("default") : std::string(args.preset_arg);
    alt_opts.threads       = args.threads_given ? args.threads_arg : 2;
    alt_opts.primary_only  = args.primary_only_flag;
    alt_opts.min_len       = args.minalign_arg;
    alt_opts.extra         = args.engine_opts_given ? std::string(args.engine_opts_arg) : std::string();
    if(args.lastz_repeat_given && args.lastz_repeat_arg != "off") {
      const std::string q = args.lastz_repeat_arg == "auto" ? "0.9998" : std::string(args.lastz_repeat_arg);
      char* end = nullptr;
      errno = 0;
      const double value = std::strtod(q.c_str(), &end);
      if(errno || q.empty() || *end || q.find_first_not_of("0123456789.+-eE") != std::string::npos ||
         !std::isfinite(value) || value <= 0 || value >= 1)
        nucmer_cmdline::error() << "--lastz-repeat expects off, auto or a quantile strictly between 0 and 1";
      alt_opts.extra += " --seed-quantile=" + q;
    }
    alt_opts.wm_kmers_file = args.wm_kmers_given ? std::string(args.wm_kmers_arg) : std::string();
    alt_opts.wm_kmer_frac  = args.wm_kmer_frac_arg;
    alt_opts.tmpdir        = args.tmpdir_given ? std::string(args.tmpdir_arg) : std::string();
    if(lastz) {
      try { mummer::alt::lz_preset_options(alt_opts.preset); }
      catch(std::exception& e) { nucmer_cmdline::error() << "--preset: " << e.what(); }
      if(args.primary_only_flag || args.wm_kmers_given)
        std::cerr << "Warning: --primary-only and --wm-kmers are ignored with --aligner lastz\n";
    } else if(alt_opts.preset != "asm5" && alt_opts.preset != "asm10" && alt_opts.preset != "asm20") {
      nucmer_cmdline::error() << "Unknown --preset '" << alt_opts.preset << "' (asm5, asm10 or asm20)";
    }
    if(!lastz && args.tmpdir_given)
      std::cerr << "Warning: --tmpdir is used by --aligner lastz only\n";
  } else if(args.paf_given || args.primary_only_flag || args.wm_kmers_given || args.engine_opts_given || args.tmpdir_given) {
    nucmer_cmdline::error() << "--paf, --primary-only, --wm-kmers, --engine-opts and --tmpdir require --aligner minimap2, winnowmap2 or lastz";
  }

  const std::string output_file =
    args.delta_given ? args.delta_arg
    : (args.sam_short_given ? args.sam_short_arg
       : (args.sam_long_given ? args.sam_long_arg
          : args.prefix_arg + ".delta"));
  std::ofstream os;
  if(!qry_arg.empty()) {
    if(qry_arg.size() != 1 && !(args.sam_short_given || args.sam_long_given))
      nucmer_cmdline::error() << "Multiple query file is only supported with the SAM output format";
    os.open(output_file);
    if(!os.good())
      nucmer_cmdline::error() << "Failed to open output file '" << output_file << '\'';

    getrealpath real_ref(ref_arg), real_qry(qry_arg[0]);
    if(args.sam_short_given || args.sam_long_given) {
      os << "@HD\tVN:1.4\tSO:unsorted\n";
    } else {
      os << real_ref << ' ' << real_qry << '\n'
         << "NUCMER\n";
    }
  }
  if(use_alt) { // minimap2 / Winnowmap2 / LASTZ engine
    const bool sam = args.sam_short_given || args.sam_long_given;
    std::ofstream paf;
    mummer::alt::output out;
    if(sam) {
      out.sam      = &os;
      out.sam_long = args.sam_long_given;
      out.on_refs  = [&](const std::vector<std::pair<std::string, int64_t>>& refs) {
        for(const auto& r : refs)
          os << "@SQ\tSN:" << r.first << "\tLN:" << r.second << '\n';
        os << "@PG\tID:nucmer\tPN:nucmer\tVN:" << PACKAGE_VERSION << "\tCL:\"" << cmdline << "\"\n";
      };
    } else {
      out.delta = &os;
    }
    if(args.paf_given) {
      paf.open(args.paf_arg);
      if(!paf.good())
        nucmer_cmdline::error() << "Failed to open PAF file '" << args.paf_arg << '\'';
      out.paf = &paf;
    }
    try {
      const int r = mummer::alt::align_files(alt_opts, ref_arg, qry_arg[0], out);
      os.close();
      if(!os.good()) nucmer_cmdline::error() << "Error while writing the output file";
      if(paf.is_open()) {
        paf.close();
        if(!paf.good()) nucmer_cmdline::error() << "Error while writing the PAF file";
      }
      if(r == 0 && args.dotplot_flag) return draw_dotplot(args, output_file);
      return r;
    } catch(std::exception& e) {
      nucmer_cmdline::error() << "Alignment with " << aligner_name << " failed: " << e.what();
    }
  }

  thread_pipe::ostream_buffered output(os);

  std::unique_ptr<mummer::nucmer::FileAligner> aligner;
  std::unique_ptr<mummer::gpu::backend>        gpu;
  std::ifstream reference;
  const bool use_gpu = args.gpu_flag || args.gpu_emulate_flag;
  if(use_gpu && !args.gpu_emulate_flag && !mummer::gpu::backend::has_cuda())
    nucmer_cmdline::error() << "--gpu: this nucmer was compiled without CUDA support (configure --enable-cuda)";
  const mummer::gpu::options gopts = gpu_options(args);
  const double run_t0 = mummer::gpu::clock_s();
  const bool   timing = args.gpu_stats_flag || args.profile_given;
  std::ostringstream timing_text;   // index and per sequence timing (stderr with --gpu-stats, PREFIX.summary.txt)
  std::unique_ptr<mummer::nucmer::record_profiler> profiler;
  if(args.profile_given) {
    profiler.reset(new mummer::nucmer::record_profiler);
    mummer::nucmer::the_record_profiler() = profiler.get();
    mummer::sw_align::set_time_cpu_dp(true);
  }
  auto index_timing = [&](const char* what, double secs, bool built) {
    if(!timing) return;
    std::ostringstream t;
    t << std::fixed << std::setprecision(1) << "nucmer: index of " << aligner->reference_info().sequence.size()
      << " bp " << what << " in " << secs << " s";
    if(built) {
      const auto& bt = mummer::mummer::last_index_build_times();
      t << " (suffix array " << bt.sa << " s, inverse " << bt.isa << " s, LCP " << bt.lcp << " s, k-mer table "
        << bt.kmer << " s)";
    }
    t << '\n';
    timing_text << t.str();
    if(args.gpu_stats_flag) std::cerr << t.str() << std::flush;
  };

  if(args.load_given) {
    const double t0 = mummer::gpu::clock_s();
    mummer::nucmer::sequence_info reference_info(ref_arg);
    mummer::mummer::sparseSA SA(reference_info.sequence, args.load_arg);
    aligner.reset(new mummer::nucmer::FileAligner(std::move(reference_info), std::move(SA), opts));
    index_timing("loaded", mummer::gpu::clock_s() - t0, false);
  } else {
    reference.open(ref_arg);
    if(!reference.good())
      nucmer_cmdline::error() << "Failed to open reference file '" << ref_arg << "'";
  }

  const size_t batch_size = args.batch_given ? args.batch_arg : std::numeric_limits<size_t>::max();
  do {
    if(!args.load_given) {
      gpu.reset(); // The back end refers to the previous aligner data
      const double t0 = mummer::gpu::clock_s();
      aligner.reset(new mummer::nucmer::FileAligner(reference, batch_size,  opts));
      index_timing("built", mummer::gpu::clock_s() - t0, true);
    }
    if(use_gpu && !gpu) {
      try {
        gpu.reset(new mummer::gpu::backend(gopts, aligner->sa(), aligner->reference_info().sequence));
        aligner->set_gpu(gpu.get());
        if(args.gpu_stats_flag)
          std::cerr << "nucmer: using " << gpu->description() << '\n';
      } catch(std::exception& e) {
        std::cerr << "Warning: GPU acceleration disabled: " << e.what() << "\nWarning: running on the CPU\n";
        gpu.reset();
        aligner->set_gpu(nullptr);
      }
    }

    if(args.sam_long_given || args.sam_short_given) { // Finish SAM header: ref sequence + program
      if(!args.batch_given) { // Batch is not compatible with SAM header
        const auto& info = aligner->reference_info();
        for(size_t i = 0; i < info.size(); ++i)
          os << "@SQ\tSN:" << info.header(i) << "\tLN:" << info.seq_size(i) << '\n';
      }
      os << "@PG\tID:nucmer\tPN:nucmer\tVN:" << PACKAGE_VERSION << "\tCL:\"" << cmdline << "\"\n";
      if(!os.good())
        nucmer_cmdline::error() << "Error while writing the SAM header";
    }


    if(args.save_given && !aligner->sa().save(args.save_arg))
      nucmer_cmdline::error() << "Can't save the suffix array to '" << args.save_arg << "'";

    stream_manager     streams(qry_arg.cbegin(), qry_arg.cend());
    // With the GPU, more threads keep more alignments in flight
    const unsigned int nb_threads = args.threads_given ? args.threads_arg : (gpu ? 32 : 2);
#ifdef _OPENMP
    if(args.threads_given) omp_set_num_threads(nb_threads);
#endif // _OPENMP

    if(!args.genome_flag) {
      sequence_parser    parser(4 * nb_threads, 10, args.max_chunk_arg, 1, streams);
      // Output in the order of the query file, unless --unordered. Sequences done early wait in memory (1 GiB at
      // most, MUMMER_ORDERED_MEM bytes for tests), then in a temporary file next to the output.
      std::unique_ptr<ordered_output> ordered;
      if(!args.unordered_flag) {
        size_t limit = (size_t)1 << 30;
        if(const char* e = getenv("MUMMER_ORDERED_MEM")) limit = (size_t)strtoull(e, nullptr, 10);
        ordered.reset(new ordered_output(os, output_file + ".order." + std::to_string(getpid()), limit));
      }

#ifdef _OPENMP
#pragma omp parallel
      {
        query_thread(aligner.get(), &parser, &output, ordered.get(), &args);
      }
#else // _OPENMP
      std::vector<std::thread> threads;
      for(unsigned int i = 0; i < nb_threads; ++i)
        threads.push_back(std::thread(query_thread, aligner.get(), &parser, &output, ordered.get(), &args));

      for(auto& th : threads)
        th.join();
#endif // _OPENMP
      if(ordered) {
        if(!ordered->finish())
          nucmer_cmdline::error() << "Error while writing the output in order (temporary file next to the output)";
        if(timing) {
          std::ostringstream t;
          auto size = [](double b) {
            std::ostringstream o;
            o << std::fixed << std::setprecision(1);
            if(b < 10 * 1048576.0) o << b / 1024 << " KiB";
            else o << b / 1048576 << " MiB";
            return o.str();
          };
          t << "nucmer: ordered output: " << size(ordered->peak_bytes()) << " held at most, "
            << size(ordered->spilled_bytes()) << " through the temporary file\n";
          timing_text << t.str();
          if(args.gpu_stats_flag) std::cerr << t.str();
        }
      }
    } else {
      // Genome flag on
      sequence_parser    parser(4, 1, 1, streams);
      query_long(aligner.get(), &parser, &output, &args);
    }
    if(gpu && args.gpu_stats_flag)
      gpu->print_stats();
    if(gpu && args.profile_given) {
      if(!gpu->write_profile(args.profile_arg))
        std::cerr << "Warning: could not write the GPU tables of --profile " << args.profile_arg << '\n';
      timing_text << gpu->stats_text();
    }
  } while(!args.load_given && reference.peek() != EOF);
  output.close();
  os.close();
  if(aligner) aligner->set_gpu(nullptr);
  gpu.reset();
  if(profiler) {
    mummer::nucmer::the_record_profiler() = nullptr;
    const auto   recs = profiler->records();
    const double run_s = mummer::gpu::clock_s() - run_t0;
    const std::string sum = records_summary(recs, run_s);
    if(args.gpu_stats_flag) std::cerr << sum;
    const std::string prefix = args.profile_arg;
    std::ofstream st(prefix + ".summary.txt");
    st << timing_text.str() << sum;
    if(!write_records(prefix + ".records.tsv", recs) || !st.good())
      std::cerr << "Warning: could not write the tables of --profile " << prefix << '\n';
  }

  if(args.dotplot_flag) return draw_dotplot(args, output_file);
  return 0;
}

// GPU acceleration back end for nucmer.
//
//  - Anchor matching (MAM / MUM / MEM): the sparse suffix array index is
//    replicated on every selected GPU. The query is cut in chunks which are
//    processed independently by the GPU threads. Chunks that exceed their
//    work budget (very long matches) are processed again on the CPU.
//
//  - Alignment extension: the sw_align dynamic programming is offloaded to
//    the GPUs through a hook in sw_align::aligner. Requests from all the
//    nucmer threads are batched together (one CUDA block per alignment).
//    Alignments between consecutive anchors of a cluster, and the forward
//    extension at the end of each cluster, do not depend on previous
//    results and are computed speculatively in large batches before the
//    sequential extension code runs.
//
// The results are identical to the CPU version of nucmer.

#ifndef __MUMMER_GPU_BACKEND_HPP__
#define __MUMMER_GPU_BACKEND_HPP__

#include <memory>
#include <string>
#include <vector>
#include <cstdint>
#include <atomic>
#include <algorithm>

#include <mummer/sparseSA.hpp>
#include <mummer/postnuc.hh>

namespace mummer {
namespace gpu {

struct options {
  std::vector<int> devices;          // CUDA device ids. Empty: all devices
  int64_t chunk          = 0;        // query positions per GPU thread (0: auto)
  int64_t budget_factor  = 48;       // work budget per chunk = budget_factor * chunk
  bool    match          = true;     // offload anchor matching
  bool    extend         = true;     // offload alignment extension (DP)
  bool    speculate      = true;     // precompute independent DPs in batches
  int64_t dp_min_cells   = 2048;     // smaller on-demand alignments stay on the CPU
  int64_t spec_min_cells = 256;      // smaller precomputed alignments stay on the CPU
  int     dp_threads     = 128;      // CUDA threads per alignment
  int64_t dp_batch       = 4096;     // max alignments per kernel launch
  int64_t dp_tb_cells    = 1 << 22;  // traceback capacity per alignment (nodes)
  double  mem_fraction   = 0.92;     // fraction of free GPU memory usable
  int     max_kernel_ms  = -1;       // target run time of an alignment kernel launch: -1 automatic (250 ms on GPUs
                                     // with a kernel time limit: Windows / WSL), 0 no limit
  bool    check          = false;    // compare every GPU result with the CPU (debug)
  bool    emulate        = false;    // run the GPU algorithms on the CPU (testing)
  int     verbose        = 0;
  // gpu26
  int     dp_kernel      = 1;        // alignment kernel: 0 gpu21, 1 fewer barriers (default), 2 v1 + on-chip diagonals
  int     route          = 0;        // alignments computed on demand: 0 GPU above dp_min_cells (gpu21), 1 always CPU,
                                     // 2 automatic (the faster of GPU and CPU, measured per kind of alignment)
  int     schedule       = 0;        // devices: 0 by number of queued alignments (gpu21), 1 by estimated work
  std::string profile;               // --profile PREFIX: tables of the run (empty: none)
};

// Match type, same values as nucmer::match_type
enum match_kind { MK_MUM = 0, MK_MUMREFERENCE = 1, MK_MAXMATCH = 2 };

struct stats {
  std::atomic<uint64_t> match_calls{0}, match_positions{0}, match_chunks{0}, match_deferred_chunks{0};
  std::atomic<uint64_t> dp_cpu{0}, dp_gpu{0}, dp_spec{0}, dp_spec_hit{0}, dp_fallback{0}, dp_check_fail{0};
  std::atomic<uint64_t> dp_cells_gpu{0};
  // gpu26: where the time goes (nanoseconds, summed over the nucmer threads)
  std::atomic<uint64_t> match_gpu_ns{0};     // matching calls on the devices (wall time of the calling threads)
  std::atomic<uint64_t> match_replay_ns{0};  // chunks matched again on the CPU
  std::atomic<uint64_t> dp_gpu_wait_ns{0};   // on demand alignments: submission to result (dp_gpu of them)
  std::atomic<uint64_t> dp_route_cpu{0};     // on demand alignments the router computed on the CPU
  std::atomic<uint64_t> dp_route_cpu_ns{0};
  std::atomic<uint64_t> spec_wait_ns{0};     // waiting for the precomputed batches
  std::atomic<uint64_t> spec_cpu{0};         // precomputed alignments left to the CPU (failed on the device)
  std::atomic<uint64_t> upload_ns{0};        // copy of the index / reference to the devices
};

// Counters of the calling thread (statistics per query sequence, nucmer --profile): the caller takes a copy before
// and after the work of a sequence
struct thread_counters {
  uint64_t gpu_jobs = 0, gpu_wait_ns = 0;     // on demand alignments on the device, submission to result
  uint64_t route_cpu = 0, route_cpu_ns = 0;   // on demand alignments the router computed on the CPU
  uint64_t spec_jobs = 0, spec_wait_ns = 0;   // precomputed alignments, time waiting for them
  uint64_t spec_hits = 0;                     // precomputed results used
  uint64_t small_cpu = 0;                     // alignments below --gpu-min-cells (computed on the CPU by nucmer)
  uint64_t match_ns = 0, replay_ns = 0;       // matching on the devices, matching replayed on the CPU
};
thread_counters& this_thread_counters();

// Monotonic seconds since the start of the program (first call)
double clock_s();

class backend_impl;

class backend {
  std::unique_ptr<backend_impl> m_impl;
public:
  // reference is the concatenated reference sequence the suffix array
  // was built on (sequence_info::sequence).
  backend(const options& opts, const ::mummer::mummer::sparseSA& sa, const std::string& reference);
  ~backend();

  // True if compiled with CUDA support (false: CPU emulation build)
  static bool has_cuda();
  // Number of usable devices (0 if none / emulation)
  static int device_count();
  // Description of the CUDA installation and devices (nucmer --gpu-info)
  static std::string info();
  // Human readable description of the devices used
  std::string description() const;

  const options& opts() const;
  stats& get_stats();

  // Find matches of query P (0-based, length Plen) against the
  // reference. Same output, in the same order, as
  // sparseSA::find{MUM,MAM,MEM}_each with flip_forward == false.
  void find_matches(const char* P, size_t Plen, int min_len, match_kind kind,
                    std::vector<::mummer::mummer::match_t>& out);

  // Alignment extension support. A query context must be opened by the
  // calling thread before the extension of a query (FastaRecordSeq) and
  // closed afterward. While open, sw_align alignments issued by the
  // calling thread are offloaded.
  //   Bseq: 1-based query sequence (Bf.seq()), Blen its length.
  void begin_query(const char* Bseq, long Blen);
  void end_query();

  // Precompute (in batches on the GPU) the alignments of extendClusters
  // that do not depend on previous results. Must be called within
  // begin_query()/end_query(), before processSyntenys_each.
  template<typename Syntenys>
  void speculate(Syntenys& syntenys, const ::mummer::postnuc::merge_syntenys& merger);

  // Non templated part of speculate. The clusters are a copy of the
  // synteny clusters sorted exactly like extendClusters() sorts them.
  struct spec_synteny {
    const char*                           Aseq;
    long                                  Alen;
    std::vector<::mummer::postnuc::Cluster> clusters;
  };
  void speculate_syntenys(std::vector<spec_synteny>& syntenys, const ::mummer::postnuc::merge_syntenys& merger);

  // Print statistics to stderr
  void print_stats() const;
  // Statistics as text (print_stats), and the tables of --profile PREFIX: PREFIX.dp_classes.tsv (device time and
  // round trips by kind of alignment), PREFIX.devices.tsv (busy time of each device per second). False on error.
  std::string stats_text() const;
  bool write_profile(const std::string& prefix) const;
};

template<typename Syntenys>
void backend::speculate(Syntenys& syntenys, const ::mummer::postnuc::merge_syntenys& merger) {
  if(!merger.DO_DELTA) return;
  std::vector<spec_synteny> specs;
  for(auto& s : syntenys) {
    if(s.clusters.empty()) continue;
    specs.push_back({ s.AfP->seq(), s.AfP->len(), s.clusters });
    // Same sort (same algorithm, same input) as in extendClusters
    std::sort(specs.back().clusters.begin(), specs.back().clusters.end(), ::mummer::postnuc::AscendingClusterSort());
  }
  speculate_syntenys(specs, merger);
}

} // namespace gpu
} // namespace mummer

#endif // __MUMMER_GPU_BACKEND_HPP__

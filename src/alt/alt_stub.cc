// Stub used when nucmer is compiled without the minimap2 / Winnowmap2
// modules (configure --disable-minimap2, no zlib or non x86-64 host).
#include <stdexcept>
#include <mummer/alt_aligners.hpp>

namespace mummer {
namespace alt {
static void unavailable() {
  throw std::runtime_error("nucmer was compiled without the minimap2 / Winnowmap2 modules");
}
bool available() { return false; }
std::string versions() { return "not available"; }
int mm2_run(const engine_options&, const char*, const char*, index_callback, batch_callback) { unavailable(); return 1; }
int wm2_run(const engine_options&, const char*, const char*, index_callback, batch_callback) { unavailable(); return 1; }
int wm2_preset_k(const std::string&) { return 15; }
std::string mm2_version() { return "not available"; }
std::string wm2_version() { return "not available"; }
std::vector<chain_t> chain_anchors(const chain_options&, const std::vector<anchor>&) { unavailable(); return {}; }
std::vector<uint64_t> repetitive_kmers(const std::vector<const std::string*>&, int, double, int, size_t, uint64_t*, uint64_t*) {
  unavailable(); return {};
}
} // namespace alt
} // namespace mummer

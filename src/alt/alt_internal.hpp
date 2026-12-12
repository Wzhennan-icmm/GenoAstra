// Internal declarations of the alternative aligners / chaining modules
// (engine independent: no minimap2 / Winnowmap2 types).
#ifndef __MUMMER_ALT_INTERNAL_HPP__
#define __MUMMER_ALT_INTERNAL_HPP__

#include <cstdint>
#include <vector>
#include <mummer/alt_aligners.hpp>

namespace mummer {
namespace alt {

// Chaining on anchors in minimap2 encoding: xy holds (x, y) pairs
//   x = rid << 32 | reference end position (0-based, inclusive)
//   y = span << 32 | query end position (0-based, inclusive), span <= 255
// sorted by x then y. On return, u holds the chains (score << 32 | number
// of anchors) and xy the anchors of the chains, concatenated, each chain
// in increasing order of position.
void mm2_lchain(bool rmq, const chain_options& c, std::vector<uint64_t>& xy, std::vector<uint64_t>& u);
void wm2_lchain(const chain_options& c, std::vector<uint64_t>& xy, std::vector<uint64_t>& u);

} // namespace alt
} // namespace mummer

#endif

#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace mnemo::stats {

// Bootstrap resamples over `replicas` units, drawn with Philox4x32-10 (rng/philox.hpp): nboot rows of `replicas`
// indices in [0, replicas), row-major. Row b reads the words of the blocks at counters (i, b mod 2^32, b / 2^32, 0),
// i = 0, 1, ..., under the key philox_key(seed, "BOO1"), four words per block in order. Each word x gives an index
// by Lemire's method: m = x * replicas in 64 bits; a word whose low half falls below 2^32 mod replicas is skipped,
// which leaves every index equally likely; the index is m >> 32. Throws std::invalid_argument for replicas = 0 or
// above 2^32 - 1.
[[nodiscard]] std::vector<std::uint32_t> philox_bootstrap_indices(std::uint64_t seed, std::size_t nboot,
                                                                  std::size_t replicas);

}  // namespace mnemo::stats

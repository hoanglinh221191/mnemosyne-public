#pragma once

#include <cstdint>
#include <span>

namespace mnemo::analysis {

// Shuffle k of a frame's null: dealt[i] is the index of the direction that O motif i is dealt, a uniformly random
// permutation drawn by Fisher-Yates from rng::Pcg32(seed, k). Seeded by the frame and the shuffle alone, so a null
// is the same however the frames are read. The nulls of the aligned clusters and of the O-O components share it.
void deal(std::span<std::uint32_t> dealt, std::uint64_t seed, std::uint64_t k);

}  // namespace mnemo::analysis

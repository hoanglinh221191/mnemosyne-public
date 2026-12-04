#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "io/frame_codec.hpp"
#include "model/topology.hpp"

namespace mnemo::analysis {

// Aligned contacts between O motifs (docs/analysis.md, "Order events"): two O motifs are in contact when their
// stickers lie closer than `contact` (minimum image) and their directions, taken as lines, are at most `angle`
// apart: |t_a . t_b| >= cos(angle). A bond between them is not needed.
struct ClusterParams {
    double contact = 1.5;  // sigma
    double angle = 30.0;   // degrees
};

// A connected component of aligned contacts.
struct AlignedCluster {
    std::vector<std::uint32_t> members;  // O motifs, ascending
    double lambda = 0.0;                 // lambda_max of Q over the members' directions
    std::size_t chains = 0;              // distinct chains among the members
    std::size_t bonds = 0;               // sticker edges with both ends in the cluster
    std::uint8_t wraps = 0;              // bit k: the cluster closes on itself around the box along axis k (x, y, z)

    [[nodiscard]] std::size_t size() const noexcept { return members.size(); }
};

// The null of one frame: the directions of its O motifs dealt out again among them at random, the positions
// kept, and the clusters found again, `shuffles` times.
struct ShuffleNull {
    std::size_t shuffles = 0;
    double mean_largest = 0.0;  // mean size of the largest cluster
    double q95 = 0.0;           // the smallest size at or above 95 % of the shuffles' largest sizes
    double q99 = 0.0;           // the same at 99 %; with fewer than 100 shuffles, the largest of them
    double qualifying = 0.0;    // fraction of shuffles with a cluster of at least min_size motifs and lambda >= min_lambda
};

// The aligned clusters of one frame. Candidate pairs come from a cell list of the O stickers, so a frame costs
// O(N) in the O motifs, and are kept for the null, which only redoes the angle test. A frame without a graph
// (a run without stickers) has no O motif.
class AlignedClusters {
public:
    // Throws std::invalid_argument for a tilted box.
    AlignedClusters(const model::Topology& topology, const io::Frame& frame, const ClusterParams& params);

    [[nodiscard]] std::size_t o_motifs() const noexcept { return directions_.size(); }
    // Every cluster, single motifs included: the largest first, clusters of one size in the order of their first
    // member.
    [[nodiscard]] const std::vector<AlignedCluster>& clusters() const noexcept { return clusters_; }

    // Shuffle k deals with rng::Pcg32(seed, k), so the null depends on the seed alone. min_size 0: no fraction
    // qualifying (NaN).
    [[nodiscard]] ShuffleNull shuffled(std::size_t shuffles, std::uint64_t seed, std::size_t min_size,
                                       double min_lambda) const;

private:
    using Vec = std::array<double, 3>;

    struct Pair {
        std::uint32_t a = 0;  // O motifs as indices into directions_, a < b
        std::uint32_t b = 0;
        Vec d{};              // sticker of b minus sticker of a, minimum image
    };

    double cos_angle_ = 1.0;
    std::vector<Vec> directions_;  // of the O motifs, in motif order
    std::vector<Pair> pairs_;      // O stickers closer than the contact distance, by a, then b
    std::vector<AlignedCluster> clusters_;
};

}  // namespace mnemo::analysis

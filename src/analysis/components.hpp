#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include "io/frame_codec.hpp"
#include "model/topology.hpp"

namespace mnemo::analysis {

// O-O components (docs/analysis.md, "O-O components and the endpoint family"): the connected components of the
// graph of O-O sticker edges of one frame. The sticker graph gives every motif at most two partners, so each one is
// an open path (a ladder) or a ring; an O motif without an O-O edge is a component of one. The size is the number
// of motifs.
struct OComponent {
    static constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

    std::vector<std::uint32_t> members;  // motifs, ascending
    std::size_t edges = 0;               // O-O edges: size - 1 on a path, size on a ring
    std::size_t chains = 0;              // distinct chains among the members
    // Pbar2: the mean over its edges of P2(t_a . t_b) = (3 (t_a . t_b)^2 - 1) / 2, t the unit direction of a motif
    // from its first to its last bead. null_max: the largest Pbar2 of the same edges over the shuffles of the
    // frame's null, which deal the directions of all its O motifs out again at random. NaN without an edge, and
    // null_max NaN without shuffles.
    double pbar2 = kNan;
    double null_max = kNan;

    [[nodiscard]] std::size_t size() const noexcept { return members.size(); }
    [[nodiscard]] bool ring() const noexcept { return edges > 0 && edges == members.size(); }
    // The orientation test: Pbar2 above every shuffle. False when either is NaN.
    [[nodiscard]] bool oriented() const noexcept { return pbar2 > null_max; }
};

// The O-O components of one frame, with the shuffle null of their Pbar2. A frame without a graph (a run without
// stickers) has no O motif.
class OComponents {
public:
    // Shuffle k deals with rng::Pcg32(seed, k) (analysis/shuffle.hpp), as the null of the aligned clusters does; the
    // commands seed it with the frame's step. Throws std::invalid_argument when the graph does not have the
    // topology's motif count or gives a motif more than two partners.
    OComponents(const model::Topology& topology, const io::Frame& frame, std::size_t shuffles, std::uint64_t seed);

    [[nodiscard]] std::size_t o_motifs() const noexcept { return o_motifs_; }
    // Every component, single motifs included: the largest first, components of one size in the order of their
    // first member.
    [[nodiscard]] const std::vector<OComponent>& components() const noexcept { return components_; }

private:
    std::size_t o_motifs_ = 0;
    std::vector<OComponent> components_;
};

}  // namespace mnemo::analysis

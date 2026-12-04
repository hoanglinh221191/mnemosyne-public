#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "graph/frame_graph.hpp"
#include "model/topology.hpp"

namespace mnemo::graph {

// A check that takes another road to R2 (docs/analysis.md, "Second link", checks): the bead graph of the two
// chains without any reduction (every backbone bond of conductance 1, every sticker edge of conductance w between
// sticker beads), grounded at the last bead of the upper chain instead of the first sticker of the lower one, and
// inverted by Gauss-Jordan elimination with partial pivoting instead of a Cholesky factor. R(a, b) is then read as
// G_aa + G_bb - 2 G_ab.
class BeadTwoChainReference {
public:
    // Throws std::domain_error when a pivot vanishes (the two chains share no edge).
    BeadTwoChainReference(const model::Topology& topology, const FrameGraph& frame, const ChainPair& pair, double w);

    // R2 between the sticker beads of motifs a and b, each on one of the two chains.
    [[nodiscard]] double resistance(std::uint32_t a, std::uint32_t b) const noexcept;

private:
    [[nodiscard]] double entry(std::size_t x, std::size_t y) const noexcept;
    [[nodiscard]] std::size_t node_of_bead(std::size_t bead) const noexcept;

    const model::Topology* topology_;
    std::size_t lower_begin_ = 0;
    std::size_t lower_beads_ = 0;
    std::size_t upper_begin_ = 0;
    std::size_t n_ = 0;  // nodes left after grounding
    std::vector<double> inverse_;
};

// The inverse of a dense square matrix (row-major) by Gauss-Jordan elimination with partial pivoting. Throws
// std::domain_error when a pivot is below `tiny` times the largest entry of its column. Used only by the checks.
[[nodiscard]] std::vector<double> gauss_jordan_inverse(std::vector<double> matrix, std::size_t n, double tiny);

}  // namespace mnemo::graph

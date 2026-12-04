#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "graph/frame_graph.hpp"
#include "graph/sticker_chains.hpp"
#include "linalg/spd.hpp"

namespace mnemo::graph {

// Effective resistance on the whole network of one frame, every backbone bond of conductance 1 and every sticker
// edge of conductance w, computed on the Kron-reduced graph of the sticker beads (sticker_chains.hpp):
//   - consecutive stickers s_i < s_(i+1) of a chain joined by 1 / (s_(i+1) - s_i);
//   - each edge of the sticker graph, inside a chain or between chains, of conductance w.
// Components are unions of chains joined by edges. Each component with at least two queried motifs is solved
// apart by linalg::LaplacianTail, its queried motifs ordered last, so that only their block of the inverse is
// formed. Results depend on the kernels and the graph only, not on the thread that builds them.
class NetworkResistance {
public:
    // query[m] != 0 for the motifs whose resistances will be asked.
    NetworkResistance(const FrameGraph& frame, double w, std::span<const std::uint8_t> query,
                      const linalg::SpdKernels& kernels, std::vector<double>& scratch);

    // R between two queried motifs; +infinity when they lie in different components.
    [[nodiscard]] double resistance(std::uint32_t a, std::uint32_t b) const noexcept;

    // Nodes of the largest component solved, 0 when none was.
    [[nodiscard]] std::size_t largest() const noexcept { return largest_; }

private:
    std::vector<std::int32_t> block_of_;  // per motif: its component's block, -1 when not solved
    std::vector<std::uint32_t> local_;    // per motif: its node in that block
    std::vector<linalg::LaplacianTail> blocks_;
    std::size_t largest_ = 0;
};

// R2: the effective resistance between motifs of two chains on the graph of these two chains alone, both backbones
// (reduced as above), the edges between them and the edges inside each of them, conductance w for every edge.
// Edges to other chains are left out, so by Rayleigh's monotonicity R <= R2.
class TwoChainResistance {
public:
    // Throws std::domain_error when the two chains share no edge (the graph falls apart).
    void build(const FrameGraph& frame, const ChainPair& pair, double w, const linalg::SpdKernels& kernels,
               std::vector<double>& scratch);
    [[nodiscard]] double resistance(std::uint32_t a, std::uint32_t b) const noexcept;

private:
    std::uint32_t lower_first_ = 0;
    std::uint32_t lower_count_ = 0;
    std::uint32_t upper_first_ = 0;
    linalg::LaplacianTail block_;
    std::vector<linalg::WeightedEdge> edges_;
};

// The reduced edges of a set of chains: consecutive stickers of each chain, then `edges` at conductance w, with
// motif m at node local[m]. Appended to out.
void append_reduced_edges(const StickerChains& chains, std::span<const std::uint32_t> chain_list,
                          std::span<const Edge> edges, double w, std::span<const std::uint32_t> local,
                          std::vector<linalg::WeightedEdge>& out);

}  // namespace mnemo::graph

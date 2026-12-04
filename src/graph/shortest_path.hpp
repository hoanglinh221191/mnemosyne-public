#pragma once

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

#include "graph/frame_graph.hpp"
#include "model/topology.hpp"

namespace mnemo::graph {

// D2: the shortest path between a motif of the lower chain and a motif of the upper chain of a pair, on the graph
// of these two chains alone that TwoChainResistance solves (resistance.hpp): consecutive stickers of each chain
// joined by their backbone bonds, each bond of length 1, and every edge between the two chains or inside either
// one of length 1 / w. The lengths are the resistances of that network, so R2 <= D2 (one path never conducts
// better than the whole network) and D2 <= L (the path through the best single anchor is one of the paths). With
// one anchor and no edge inside either chain the graph is a tree and D2 = L.
//
// The graph is built here from the sticker beads and the frame's edges, not from append_reduced_edges, and solved
// by Dijkstra (dense, the graph has a few tens of nodes) from every motif of the lower chain.
class TwoChainPath {
public:
    // Throws std::domain_error when the two chains share no edge.
    void build(const FrameGraph& frame, const ChainPair& pair, double w);

    // a on the lower chain, b on the upper one.
    [[nodiscard]] double distance(std::uint32_t a, std::uint32_t b) const noexcept {
        return table_[static_cast<std::size_t>(a - lower_first_) * upper_count_ + (b - upper_first_)];
    }

private:
    std::uint32_t lower_first_ = 0;
    std::uint32_t lower_count_ = 0;
    std::uint32_t upper_first_ = 0;
    std::uint32_t upper_count_ = 0;
    std::vector<double> table_;  // lower_count_ x upper_count_
    std::vector<std::vector<std::pair<std::uint32_t, double>>> adjacency_;
    std::vector<double> dist_;
    std::vector<std::uint8_t> done_;
};

// A check that takes another road to D2: the unreduced bead graph of the two chains (every backbone bond of length
// 1, every sticker edge of length 1 / w between sticker beads), by Dijkstra with a binary heap from the sticker
// bead of a. The distances from the last source are kept, so rows sorted by a cost one search per a.
class BeadTwoChainPath {
public:
    BeadTwoChainPath(const model::Topology& topology, const FrameGraph& frame, const ChainPair& pair, double w);

    [[nodiscard]] double distance(std::uint32_t a, std::uint32_t b);

private:
    [[nodiscard]] std::size_t node_of_bead(std::size_t bead) const noexcept;

    const model::Topology* topology_;
    std::size_t lower_begin_ = 0;
    std::size_t lower_beads_ = 0;
    std::size_t upper_begin_ = 0;
    std::vector<std::vector<std::pair<std::size_t, double>>> adjacency_;
    std::size_t source_ = static_cast<std::size_t>(-1);
    std::vector<double> dist_;
};

}  // namespace mnemo::graph

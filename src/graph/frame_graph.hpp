#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "graph/sticker_chains.hpp"
#include "io/graph_codec.hpp"

namespace mnemo::graph {

using Edge = std::array<std::uint32_t, 2>;

// An edge between two chains, oriented: u on the lower chain, v on the higher one.
struct Anchor {
    std::uint32_t u = 0;
    std::uint32_t v = 0;
};

// Two chains that share at least one edge, and their anchors: anchors()[first, first + count).
struct ChainPair {
    std::uint32_t lower = 0;
    std::uint32_t upper = 0;
    std::uint32_t first = 0;
    std::uint32_t count = 0;
};

// The sticker graph of one frame, arranged for the risk set (docs/analysis.md, "Second link"): degrees and
// labels of the motifs, the chain pairs that share edges with their anchors, and the edges inside each chain.
class FrameGraph {
public:
    // Throws std::invalid_argument when the snapshot does not fit the chains or a motif has more than two edges.
    FrameGraph(const StickerChains& chains, const io::GraphSnapshot& snapshot);

    [[nodiscard]] const StickerChains& chains() const noexcept { return *chains_; }
    [[nodiscard]] std::span<const Edge> edges() const noexcept { return edges_; }
    [[nodiscard]] std::uint8_t degree(std::uint32_t motif) const noexcept { return degree_[motif]; }
    [[nodiscard]] std::uint8_t label(std::uint32_t motif) const noexcept { return z_[motif]; }
    // An edge inside chain c.
    [[nodiscard]] bool has_loop(std::size_t c) const noexcept { return intra_first_[c + 1] > intra_first_[c]; }
    // Sorted by (lower, upper).
    [[nodiscard]] std::span<const ChainPair> pairs() const noexcept { return pairs_; }
    [[nodiscard]] std::span<const Anchor> anchors(const ChainPair& pair) const noexcept {
        return std::span<const Anchor>(anchors_).subspan(pair.first, pair.count);
    }
    [[nodiscard]] std::span<const Edge> intra_edges(std::size_t c) const noexcept {
        return std::span<const Edge>(intra_).subspan(intra_first_[c], intra_first_[c + 1] - intra_first_[c]);
    }
    [[nodiscard]] bool linked(std::uint32_t a, std::uint32_t b) const noexcept;

private:
    const StickerChains* chains_;
    std::vector<Edge> edges_;
    std::vector<std::uint8_t> degree_;
    std::vector<std::uint8_t> z_;
    std::vector<std::array<std::uint32_t, 2>> partners_;  // kNone when the slot is free
    std::vector<ChainPair> pairs_;
    std::vector<Anchor> anchors_;
    std::vector<Edge> intra_;
    std::vector<std::uint32_t> intra_first_;
};

// Lraw: the shortest backbone path from a (on the lower chain of the pair) to b (on the upper one) through one
// anchor, min over anchors (u, v) of |s_a - s_u| + |s_b - s_v| in backbone bonds (s: sticker bead).
[[nodiscard]] std::int64_t backbone_path(const StickerChains& chains, std::uint32_t a, std::uint32_t b,
                                         std::span<const Anchor> anchors) noexcept;

}  // namespace mnemo::graph

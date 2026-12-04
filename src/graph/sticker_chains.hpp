#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "model/topology.hpp"

namespace mnemo::graph {

// The sticker beads of every chain: the nodes left by the Kron reduction of the bead network
// (docs/analysis.md, "Second link: risk set, anchors and resistances").
//
// A bead that is not a sticker carries only backbone bonds, so it has degree 1 or 2 and its elimination from the
// Laplacian is exact: a chain end beyond the last sticker drops out (no current through it) and a run of spacer
// beads between two stickers becomes one resistor of as many bonds. Every edge of the sticker graph joins two
// sticker beads (the tether acts on motif_sticker), which StickerChains::of checks of the topology.
struct StickerChains {
    std::vector<std::uint32_t> first_motif;  // chain c holds motifs [first_motif[c], first_motif[c + 1])
    std::vector<std::uint32_t> chain;        // chain of each motif
    std::vector<std::int64_t> bead;          // sticker bead of each motif, a global bead index

    [[nodiscard]] std::size_t chains() const noexcept { return first_motif.empty() ? 0 : first_motif.size() - 1; }
    [[nodiscard]] std::size_t motifs() const noexcept { return chain.size(); }
    [[nodiscard]] std::uint32_t motifs_of(std::size_t c) const noexcept { return first_motif[c + 1] - first_motif[c]; }

    // Throws std::invalid_argument unless motifs are numbered chain by chain, each motif's sticker bead is one of
    // its own beads on its own chain, and the stickers of a chain increase along it.
    [[nodiscard]] static StickerChains of(const model::Topology& topology);
};

}  // namespace mnemo::graph

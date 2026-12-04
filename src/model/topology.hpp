#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace mnemo::model {

// One chain type: `beads` beads carrying `motifs` motifs of `motif_length` consecutive beads each,
// spread as evenly as whole bead counts allow, with spacers at both chain ends.
struct ChainSpec {
    std::size_t beads = 32;
    std::size_t motifs = 4;
    std::size_t motif_length = 4;
};

// Linear bead-spring chains stored back to back. Bonds join consecutive beads of a chain, and a bend
// angle is centred on every bead with a neighbour on both sides. A motif owns its beads; its sticker
// is the bead at offset motif_length / 2, and its direction runs from its first bead to its last.
// Motifs are numbered chain by chain.
struct Topology {
    std::size_t chain_count = 0;
    std::vector<std::uint32_t> chain_begin;  // chain c owns beads [chain_begin[c], chain_begin[c + 1])
    std::vector<std::int32_t> bead_motif;    // owning motif of each bead, -1 for spacer beads
    std::vector<std::uint32_t> motif_first;
    std::vector<std::uint32_t> motif_last;
    std::vector<std::uint32_t> motif_sticker;
    std::vector<std::uint32_t> motif_chain;

    [[nodiscard]] std::size_t bead_count() const noexcept { return bead_motif.size(); }
    [[nodiscard]] std::size_t motif_count() const noexcept { return motif_sticker.size(); }
};

// `chains` copies of one chain type. Throws std::invalid_argument when the spec does not fit.
[[nodiscard]] Topology make_uniform_topology(std::size_t chains, const ChainSpec& spec);

}  // namespace mnemo::model

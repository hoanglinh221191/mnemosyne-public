#include "graph/sticker_chains.hpp"

#include <format>
#include <stdexcept>

namespace mnemo::graph {

StickerChains StickerChains::of(const model::Topology& topology) {
    const std::size_t motifs = topology.motif_count();
    if (topology.motif_chain.size() != motifs || topology.chain_begin.size() != topology.chain_count + 1) {
        throw std::invalid_argument("sticker chains: the topology's motif and chain tables disagree");
    }
    StickerChains out;
    out.first_motif.assign(topology.chain_count + 1, 0);
    out.chain.resize(motifs);
    out.bead.resize(motifs);
    std::size_t next = 0;
    for (std::size_t c = 0; c < topology.chain_count; ++c) {
        out.first_motif[c] = static_cast<std::uint32_t>(next);
        std::int64_t previous = -1;
        while (next < motifs && topology.motif_chain[next] == c) {
            const std::uint32_t sticker = topology.motif_sticker[next];
            if (sticker < topology.chain_begin[c] || sticker >= topology.chain_begin[c + 1] ||
                sticker >= topology.bead_count() || topology.bead_motif[sticker] != static_cast<std::int32_t>(next) ||
                static_cast<std::int64_t>(sticker) <= previous) {
                throw std::invalid_argument(std::format(
                    "sticker chains: motif {} has sticker bead {}, which is not one of its own beads on chain {} after "
                    "the previous sticker",
                    next, sticker, c));
            }
            out.chain[next] = static_cast<std::uint32_t>(c);
            out.bead[next] = sticker;
            previous = sticker;
            ++next;
        }
    }
    if (next != motifs) {
        throw std::invalid_argument("sticker chains: motifs are not numbered chain by chain");
    }
    out.first_motif[topology.chain_count] = static_cast<std::uint32_t>(motifs);
    return out;
}

}  // namespace mnemo::graph

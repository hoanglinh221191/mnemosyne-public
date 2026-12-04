#include "model/topology.hpp"

#include <format>
#include <limits>
#include <stdexcept>

namespace mnemo::model {
namespace {

// Spacer beads in gap k of a chain: gap 0 precedes the first motif, gap `motifs` follows the last.
std::size_t gap_length(std::size_t free_beads, std::size_t gaps, std::size_t k) noexcept {
    return free_beads * (k + 1) / gaps - free_beads * k / gaps;
}

}  // namespace

Topology make_uniform_topology(std::size_t chains, const ChainSpec& spec) {
    if (chains == 0) {
        throw std::invalid_argument("need at least one chain");
    }
    if (spec.beads < 3) {
        throw std::invalid_argument(std::format("a chain needs at least 3 beads, got {}", spec.beads));
    }
    if (spec.motifs > 0 && spec.motif_length < 2) {
        throw std::invalid_argument("a motif needs at least 2 beads to define its direction");
    }
    if (spec.motifs > 0 && spec.motifs > spec.beads / spec.motif_length) {
        throw std::invalid_argument(std::format("{} motifs of {} beads do not fit in a chain of {} beads",
                                                spec.motifs, spec.motif_length, spec.beads));
    }
    const auto index_limit = static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max());
    if (chains > index_limit / spec.beads) {
        throw std::invalid_argument("too many beads for 32-bit bead indices");
    }

    const std::size_t total = chains * spec.beads;
    const std::size_t free_beads = spec.beads - spec.motifs * spec.motif_length;
    const std::size_t gaps = spec.motifs + 1;

    Topology topology;
    topology.chain_count = chains;
    topology.chain_begin.resize(chains + 1);
    topology.bead_motif.assign(total, -1);
    for (std::vector<std::uint32_t>* motif_array :
         {&topology.motif_first, &topology.motif_last, &topology.motif_sticker, &topology.motif_chain}) {
        motif_array->reserve(chains * spec.motifs);
    }

    for (std::size_t chain = 0; chain < chains; ++chain) {
        const std::size_t base = chain * spec.beads;
        topology.chain_begin[chain] = static_cast<std::uint32_t>(base);
        std::size_t offset = gap_length(free_beads, gaps, 0);
        for (std::size_t m = 0; m < spec.motifs; ++m) {
            const std::size_t first = base + offset;
            const auto motif = static_cast<std::int32_t>(topology.motif_sticker.size());
            for (std::size_t bead = first; bead < first + spec.motif_length; ++bead) {
                topology.bead_motif[bead] = motif;
            }
            topology.motif_first.push_back(static_cast<std::uint32_t>(first));
            topology.motif_last.push_back(static_cast<std::uint32_t>(first + spec.motif_length - 1));
            topology.motif_sticker.push_back(static_cast<std::uint32_t>(first + spec.motif_length / 2));
            topology.motif_chain.push_back(static_cast<std::uint32_t>(chain));
            offset += spec.motif_length + gap_length(free_beads, gaps, m + 1);
        }
    }
    topology.chain_begin[chains] = static_cast<std::uint32_t>(total);
    return topology;
}

}  // namespace mnemo::model

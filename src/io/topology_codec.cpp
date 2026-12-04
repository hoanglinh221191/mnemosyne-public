#include "io/topology_codec.hpp"

#include <algorithm>
#include <format>
#include <vector>

namespace mnemo::io {

Bytes encode_topology(const model::Topology& topology) {
    Bytes out;
    ByteWriter writer(out);
    writer.put(checked_cast<std::uint32_t>(topology.chain_count, "the chain count"));
    writer.put(checked_cast<std::uint32_t>(topology.bead_count(), "the bead count"));
    writer.put(checked_cast<std::uint32_t>(topology.motif_count(), "the motif count"));
    writer.put_array(std::span<const std::uint32_t>(topology.chain_begin));
    for (const std::vector<std::uint32_t>* list :
         {&topology.motif_first, &topology.motif_last, &topology.motif_sticker, &topology.motif_chain}) {
        writer.put_array(std::span<const std::uint32_t>(*list));
    }
    return out;
}

model::Topology decode_topology(std::span<const std::uint8_t> payload) {
    ByteReader reader(payload);
    model::Topology topology;
    const auto chains = reader.get<std::uint32_t>();
    const auto beads = reader.get<std::uint32_t>();
    const auto motifs = reader.get<std::uint32_t>();
    topology.chain_count = chains;
    topology.chain_begin.resize(std::size_t{chains} + 1);
    reader.get_array(std::span<std::uint32_t>(topology.chain_begin));
    for (std::vector<std::uint32_t>* list :
         {&topology.motif_first, &topology.motif_last, &topology.motif_sticker, &topology.motif_chain}) {
        list->resize(motifs);
        reader.get_array(std::span<std::uint32_t>(*list));
    }
    // Every chain needs a bead: a frame stores one head per chain.
    const bool chains_hold_beads =
        std::adjacent_find(topology.chain_begin.begin(), topology.chain_begin.end(),
                           [](std::uint32_t left, std::uint32_t right) { return left >= right; }) ==
        topology.chain_begin.end();
    if (reader.remaining() != 0 || topology.chain_begin.front() != 0 || topology.chain_begin.back() != beads ||
        !chains_hold_beads) {
        throw FormatError("the TOPOLOGY record's chains do not split its beads into non-empty chains");
    }
    topology.bead_motif.assign(beads, -1);
    for (std::uint32_t m = 0; m < motifs; ++m) {
        const std::uint32_t first = topology.motif_first[m];
        const std::uint32_t last = topology.motif_last[m];
        const std::uint32_t sticker = topology.motif_sticker[m];
        if (first > last || last >= beads || sticker < first || sticker > last || topology.motif_chain[m] >= chains) {
            throw FormatError(std::format("motif {} of the TOPOLOGY record is out of range", m));
        }
        for (std::uint32_t bead = first; bead <= last; ++bead) {
            topology.bead_motif[bead] = static_cast<std::int32_t>(m);
        }
    }
    return topology;
}

bool same_topology(const model::Topology& a, const model::Topology& b) noexcept {
    return a.chain_count == b.chain_count && a.chain_begin == b.chain_begin && a.bead_motif == b.bead_motif &&
           a.motif_first == b.motif_first && a.motif_last == b.motif_last && a.motif_sticker == b.motif_sticker &&
           a.motif_chain == b.motif_chain;
}

}  // namespace mnemo::io

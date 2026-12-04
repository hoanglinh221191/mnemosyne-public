#include "io/graph_codec.hpp"

#include <format>

#include "io/bitpack.hpp"

namespace mnemo::io {

GraphSnapshot snapshot_of(const stickers::StickerState& stickers) {
    GraphSnapshot graph;
    graph.z.reserve(stickers.z.size());
    for (const std::uint8_t state : stickers.z) {
        graph.z.push_back(state != 0 ? 1 : 0);
    }
    const auto motifs = static_cast<std::uint32_t>(stickers.graph.motif_count());
    for (std::uint32_t a = 0; a < motifs; ++a) {
        for (const std::uint32_t b : stickers.graph.partners(a)) {
            if (b != stickers::kNoMotif && b > a) {
                graph.edges.push_back({a, b});
            }
        }
    }
    return graph;
}

void encode_graph(const GraphSnapshot& graph, Bytes& out) {
    ByteWriter writer(out);
    writer.put(checked_cast<std::uint32_t>(graph.z.size(), "the motif count"));
    Bytes mask((graph.z.size() + 7) / 8, 0);
    for (std::size_t a = 0; a < graph.z.size(); ++a) {
        if (graph.z[a] != 0) {
            mask[a / 8] = static_cast<std::uint8_t>(mask[a / 8] | (1U << (a % 8)));
        }
    }
    writer.put_array(std::span<const std::uint8_t>(mask));
    writer.put(checked_cast<std::uint32_t>(graph.edges.size(), "the edge count"));
    std::vector<std::uint32_t> first;
    std::vector<std::uint32_t> second;
    first.reserve(graph.edges.size());
    second.reserve(graph.edges.size());
    std::uint32_t previous = 0;
    for (const auto& [a, b] : graph.edges) {
        first.push_back(a - previous);
        second.push_back(b);
        previous = a;
    }
    pack(first, out);
    pack(second, out);
}

GraphSnapshot decode_graph(ByteReader& in) {
    GraphSnapshot graph;
    const auto motifs = in.get<std::uint32_t>();
    const std::span<const std::uint8_t> mask = in.take((std::size_t{motifs} + 7) / 8);
    graph.z.resize(motifs);
    for (std::size_t a = 0; a < motifs; ++a) {
        graph.z[a] = static_cast<std::uint8_t>((mask[a / 8] >> (a % 8)) & 1U);
    }
    const auto edges = in.get<std::uint32_t>();
    if (edges > motifs) {
        throw FormatError(std::format("a graph of {} motifs cannot hold {} edges of valence two", motifs, edges));
    }
    std::vector<std::uint32_t> first(edges);
    std::vector<std::uint32_t> second(edges);
    unpack(in, first);
    unpack(in, second);
    graph.edges.reserve(edges);
    std::uint64_t a = 0;
    for (std::size_t k = 0; k < edges; ++k) {
        a += first[k];
        const std::uint32_t b = second[k];
        if (a >= b || b >= motifs || (k > 0 && std::array<std::uint64_t, 2>{a, b} <=
                                                   std::array<std::uint64_t, 2>{graph.edges.back()[0],
                                                                                graph.edges.back()[1]})) {
            throw FormatError(std::format("edge {} of a stored graph is out of range or out of order", k));
        }
        graph.edges.push_back({static_cast<std::uint32_t>(a), b});
    }
    return graph;
}

}  // namespace mnemo::io

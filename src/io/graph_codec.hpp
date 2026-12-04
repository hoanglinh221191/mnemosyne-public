#pragma once

#include <array>
#include <cstdint>
#include <vector>

#include "io/bytes.hpp"
#include "stickers/graph.hpp"

namespace mnemo::io {

// The sticker graph and the motif states, as frames and GRAPH records store them: u32 motifs, a bitmask
// of O motifs (bit a % 8 of byte a / 8), u32 edges, then the edges (a < b, sorted) as packed differences
// of a and packed b.
struct GraphSnapshot {
    std::vector<std::uint8_t> z;                      // 1 for an O motif
    std::vector<std::array<std::uint32_t, 2>> edges;  // a < b, sorted

    friend bool operator==(const GraphSnapshot&, const GraphSnapshot&) = default;
};

[[nodiscard]] GraphSnapshot snapshot_of(const stickers::StickerState& stickers);

void encode_graph(const GraphSnapshot& graph, Bytes& out);

// Throws FormatError for edges out of range or out of order.
[[nodiscard]] GraphSnapshot decode_graph(ByteReader& in);

}  // namespace mnemo::io

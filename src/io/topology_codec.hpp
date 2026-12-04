#pragma once

#include <cstdint>
#include <span>

#include "io/bytes.hpp"
#include "model/topology.hpp"

namespace mnemo::io {

// TOPOLOGY payload: u32 chains, beads and motifs, then u32 arrays: chain_begin (chains + 1 entries), and
// motif_first, motif_last, motif_sticker and motif_chain (one entry per motif).
[[nodiscard]] Bytes encode_topology(const model::Topology& topology);

// Throws FormatError when the arrays do not describe chains and motifs.
[[nodiscard]] model::Topology decode_topology(std::span<const std::uint8_t> payload);

[[nodiscard]] bool same_topology(const model::Topology& a, const model::Topology& b) noexcept;

}  // namespace mnemo::io

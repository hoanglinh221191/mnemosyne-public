#pragma once

#include <cstdint>
#include <span>
#include <vector>

#include "io/bytes.hpp"
#include "stickers/reactions.hpp"

namespace mnemo::io {

// EVENTS payload: u64 first step, u32 count, then packed step differences (the first from the first
// step), packed kinds (0 link, 1 unlink, 2 to O, 3 to D), packed a and packed b + 1 (0 for a switch).
// Events must come in the order applied, so their steps never decrease.
[[nodiscard]] Bytes encode_events(std::span<const stickers::ReactionEvent> events);

[[nodiscard]] std::vector<stickers::ReactionEvent> decode_events(std::span<const std::uint8_t> payload);

}  // namespace mnemo::io

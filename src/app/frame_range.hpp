#pragma once

#include <cstddef>
#include <limits>
#include <string_view>
#include <vector>

namespace mnemo::app {

// Frame indices "first:last:stride", LAST included and every part optional: "100:", ":50", "::10".
struct FrameRange {
    std::size_t first = 0;
    std::size_t last = std::numeric_limits<std::size_t>::max();
    std::size_t stride = 1;
};

// Throws std::invalid_argument naming `option` for a malformed range.
[[nodiscard]] FrameRange parse_frame_range(std::string_view text, std::string_view option);

// The indices of `range` below `count`.
[[nodiscard]] std::vector<std::size_t> indices_in(const FrameRange& range, std::size_t count);

}  // namespace mnemo::app

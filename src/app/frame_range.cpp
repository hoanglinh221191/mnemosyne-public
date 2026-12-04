#include "app/frame_range.hpp"

#include <charconv>
#include <format>
#include <stdexcept>

namespace mnemo::app {

FrameRange parse_frame_range(std::string_view text, std::string_view option) {
    FrameRange range;
    std::size_t* parts[] = {&range.first, &range.last, &range.stride};
    std::size_t part = 0;
    while (true) {
        const std::size_t colon = text.find(':');
        const std::string_view piece = text.substr(0, colon);
        if (part == 3) {
            throw std::invalid_argument(std::format("{} takes first:last:stride", option));
        }
        if (!piece.empty()) {
            const std::from_chars_result result = std::from_chars(piece.data(), piece.data() + piece.size(), *parts[part]);
            if (result.ec != std::errc{} || result.ptr != piece.data() + piece.size()) {
                throw std::invalid_argument(std::format("{}: '{}' is not a frame index", option, piece));
            }
        }
        ++part;
        if (colon == std::string_view::npos) {
            break;
        }
        text = text.substr(colon + 1);
    }
    if (range.stride == 0) {
        throw std::invalid_argument(std::format("{}: the stride must be at least 1", option));
    }
    return range;
}

std::vector<std::size_t> indices_in(const FrameRange& range, std::size_t count) {
    std::vector<std::size_t> indices;
    for (std::size_t index = range.first; index < count && index <= range.last; index += range.stride) {
        indices.push_back(index);
    }
    return indices;
}

}  // namespace mnemo::app

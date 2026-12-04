#pragma once

#include <cstdint>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "io/bytes.hpp"

namespace mnemo::io {

// FILE and SEGMENT payloads are text: key=value lines, then, in a FILE, a line "[arg.in]" followed by the
// effective arg.in of the run.
using Fields = std::vector<std::pair<std::string, std::string>>;

inline constexpr std::string_view kFormatName = "mnemo";
inline constexpr std::string_view kFormatVersion = "1";

[[nodiscard]] Bytes text_payload(const Fields& fields, std::string_view arg_in = {});

[[nodiscard]] inline std::string_view as_text(std::span<const std::uint8_t> payload) noexcept {
    return {reinterpret_cast<const char*>(payload.data()), payload.size()};
}

// The value of `key` before the [arg.in] line, or an empty string.
[[nodiscard]] std::string field_value(std::string_view text, std::string_view key);

// What follows the [arg.in] line, or an empty string.
[[nodiscard]] std::string payload_arg_in(std::string_view text);

}  // namespace mnemo::io

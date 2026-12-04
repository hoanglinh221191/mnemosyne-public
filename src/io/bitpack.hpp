#pragma once

#include <cstddef>
#include <cstdint>
#include <span>

#include "io/bytes.hpp"

namespace mnemo::io {

// Values go in blocks of 128: one byte with the bit width w of the block's largest value (0-32), then
// the block's values at w bits each, low bits first. The last block may hold fewer values.
inline constexpr std::size_t kPackBlock = 128;

// Small signed values to small unsigned ones: 0, -1, 1, -2, ... -> 0, 1, 2, 3, ...
[[nodiscard]] constexpr std::uint32_t zigzag(std::int32_t value) noexcept {
    return (static_cast<std::uint32_t>(value) << 1U) ^ static_cast<std::uint32_t>(value >> 31);
}

[[nodiscard]] constexpr std::int32_t unzigzag(std::uint32_t value) noexcept {
    return static_cast<std::int32_t>((value >> 1U) ^ (0U - (value & 1U)));
}

void pack(std::span<const std::uint32_t> values, Bytes& out);

// Reads values.size() values written by pack(); throws FormatError on a width above 32 or a short payload.
void unpack(ByteReader& in, std::span<std::uint32_t> values);

}  // namespace mnemo::io

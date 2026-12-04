#pragma once

#include <cstdint>
#include <span>

namespace mnemo::io {

// CRC-32C (Castagnoli), as in iSCSI and ext4: crc32c("123456789") = 0xE3069283. Pass the previous value
// to continue a checksum over several pieces.
[[nodiscard]] std::uint32_t crc32c(std::span<const std::uint8_t> data, std::uint32_t previous = 0) noexcept;

}  // namespace mnemo::io

#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "io/bytes.hpp"

namespace mnemo::io {

enum class ColumnType : std::uint8_t { kU64, kF64 };

struct Column {
    std::string name;
    ColumnType type = ColumnType::kF64;
};

// The FILE key "columns": name:type pairs separated by commas, type u64 or f64.
[[nodiscard]] std::string columns_text(std::span<const Column> columns);
[[nodiscard]] std::vector<Column> parse_columns(std::string_view text);

// ENERGY payload: u32 rows, u32 columns, then the values column after column, 8 bytes each: a u64, or the
// bits of an f64. `values` holds the rows one after another.
[[nodiscard]] Bytes encode_energy_block(std::size_t columns, std::span<const std::uint64_t> values);

struct EnergyBlock {
    std::size_t rows = 0;
    std::size_t columns = 0;
    std::vector<std::uint64_t> values;  // rows one after another
};

[[nodiscard]] EnergyBlock decode_energy_block(std::span<const std::uint8_t> payload);

}  // namespace mnemo::io

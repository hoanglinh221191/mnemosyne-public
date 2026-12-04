#include "io/energy_codec.hpp"

#include <format>
#include <stdexcept>

namespace mnemo::io {

std::string columns_text(std::span<const Column> columns) {
    std::string text;
    for (const Column& column : columns) {
        if (!text.empty()) {
            text += ',';
        }
        text += column.name;
        text += column.type == ColumnType::kU64 ? ":u64" : ":f64";
    }
    return text;
}

std::vector<Column> parse_columns(std::string_view text) {
    std::vector<Column> columns;
    while (!text.empty()) {
        const std::size_t comma = text.find(',');
        const std::string_view item = text.substr(0, comma);
        text = comma == std::string_view::npos ? std::string_view{} : text.substr(comma + 1);
        const std::size_t colon = item.rfind(':');
        if (colon == std::string_view::npos || colon == 0) {
            throw FormatError(std::format("'{}' is not a column name:type", item));
        }
        const std::string_view type = item.substr(colon + 1);
        if (type != "u64" && type != "f64") {
            throw FormatError(std::format("column '{}' has type '{}', not u64 or f64", item.substr(0, colon), type));
        }
        columns.push_back({std::string(item.substr(0, colon)), type == "u64" ? ColumnType::kU64 : ColumnType::kF64});
    }
    return columns;
}

Bytes encode_energy_block(std::size_t columns, std::span<const std::uint64_t> values) {
    if (columns == 0 || values.size() % columns != 0) {
        throw std::invalid_argument("an energy block needs whole rows");
    }
    const std::size_t rows = values.size() / columns;
    Bytes out;
    ByteWriter writer(out);
    writer.put(checked_cast<std::uint32_t>(rows, "the row count of an energy block"));
    writer.put(checked_cast<std::uint32_t>(columns, "the column count"));
    out.reserve(out.size() + values.size() * 8);
    for (std::size_t c = 0; c < columns; ++c) {
        for (std::size_t r = 0; r < rows; ++r) {
            writer.put(values[r * columns + c]);
        }
    }
    return out;
}

EnergyBlock decode_energy_block(std::span<const std::uint8_t> payload) {
    ByteReader reader(payload);
    EnergyBlock block;
    block.rows = reader.get<std::uint32_t>();
    block.columns = reader.get<std::uint32_t>();
    if (block.columns == 0 || block.rows > reader.remaining() / 8 / block.columns ||
        reader.remaining() != block.rows * block.columns * 8) {
        throw FormatError(std::format("an energy block of {} x {} values holds {} bytes", block.rows, block.columns,
                                      reader.remaining()));
    }
    block.values.resize(block.rows * block.columns);
    for (std::size_t c = 0; c < block.columns; ++c) {
        for (std::size_t r = 0; r < block.rows; ++r) {
            block.values[r * block.columns + c] = reader.get<std::uint64_t>();
        }
    }
    return block;
}

}  // namespace mnemo::io

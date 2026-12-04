#include "stress/rows.hpp"

#include <bit>
#include <string>

namespace mnemo::stress {

std::vector<io::Column> stress_columns() {
    using enum io::ColumnType;
    std::vector<io::Column> columns{{"step", kU64}, {"time", kF64}, {"dpd_steps", kU64}, {"pressure", kF64}};
    for (const std::string_view prefix : kTensorPrefixes) {
        for (const std::string_view component : kComponents) {
            columns.push_back({std::string(prefix) + "_" + std::string(component), kF64});
        }
    }
    return columns;
}

std::vector<std::uint64_t> stress_row(std::uint64_t step, double time, const PressureParts& parts) {
    const Tensor total = parts.total();
    const std::array<Tensor, kTensorPrefixes.size()> tensors{total,      parts.kinetic, parts.wca, parts.fene,
                                                             parts.bend, parts.sticker, parts.dpd};
    std::vector<std::uint64_t> row{step, std::bit_cast<std::uint64_t>(time), parts.dpd_steps,
                                   std::bit_cast<std::uint64_t>((total(0, 0) + total(1, 1) + total(2, 2)) / 3.0)};
    for (const Tensor& tensor : tensors) {
        for (const double value : symmetric_part(tensor)) {
            row.push_back(std::bit_cast<std::uint64_t>(value));
        }
    }
    return row;
}

}  // namespace mnemo::stress

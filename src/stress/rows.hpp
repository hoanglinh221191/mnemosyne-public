#pragma once

#include <array>
#include <cstdint>
#include <string_view>
#include <vector>

#include "io/energy_codec.hpp"
#include "stress/pressure.hpp"

namespace mnemo::stress {

// The tensors of a stress.mnm row in column order, by prefix: the total P, then its parts.
inline constexpr std::array<std::string_view, 7> kTensorPrefixes{"p",    "kinetic", "wca", "fene",
                                                                 "bend", "sticker", "dpd"};
// The components of each, those of the symmetric part.
inline constexpr std::array<std::string_view, 6> kComponents{"xx", "yy", "zz", "xy", "xz", "yz"};

// The columns of stress.mnm (docs/io_formats.md): step, time, dpd_steps, pressure = (P_xx + P_yy + P_zz) / 3,
// then <prefix>_<component> for every prefix and component above.
[[nodiscard]] std::vector<io::Column> stress_columns();

// One row of stress.mnm, each value as RunOutput stores it (a u64, or the bits of an f64).
[[nodiscard]] std::vector<std::uint64_t> stress_row(std::uint64_t step, double time, const PressureParts& parts);

}  // namespace mnemo::stress

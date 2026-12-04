#pragma once

#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace mnemo::rng {

// Philox4x32-10 (Salmon, Moraes, Dror and Shaw, SC'11), a counter-based generator: each block of four
// 32-bit words is a pure function of a 128-bit counter and a 64-bit key. Tying the counter to
// (step, bead, bead) makes a random number independent of the order and the thread that draws it.
using PhiloxCounter = std::array<std::uint32_t, 4>;
using PhiloxKey = std::array<std::uint32_t, 2>;

[[nodiscard]] constexpr PhiloxCounter philox4x32_10(PhiloxCounter counter, PhiloxKey key) noexcept {
    constexpr std::uint32_t kMultiplier0 = 0xD2511F53U;
    constexpr std::uint32_t kMultiplier1 = 0xCD9E8D57U;
    constexpr std::uint32_t kWeyl0 = 0x9E3779B9U;
    constexpr std::uint32_t kWeyl1 = 0xBB67AE85U;
    for (int round = 0; round < 10; ++round) {
        if (round > 0) {
            key[0] += kWeyl0;
            key[1] += kWeyl1;
        }
        const std::uint64_t product0 = static_cast<std::uint64_t>(kMultiplier0) * counter[0];
        const std::uint64_t product1 = static_cast<std::uint64_t>(kMultiplier1) * counter[2];
        const auto high0 = static_cast<std::uint32_t>(product0 >> 32U);
        const auto low0 = static_cast<std::uint32_t>(product0);
        const auto high1 = static_cast<std::uint32_t>(product1 >> 32U);
        const auto low1 = static_cast<std::uint32_t>(product1);
        counter = {high1 ^ counter[1] ^ key[0], low1, high0 ^ counter[3] ^ key[1], low0};
    }
    return counter;
}

// Key from a seed and a stream tag, so that different uses of one seed draw unrelated numbers.
[[nodiscard]] constexpr PhiloxKey philox_key(std::uint64_t seed, std::uint32_t stream) noexcept {
    return {static_cast<std::uint32_t>(seed), static_cast<std::uint32_t>(seed >> 32U) ^ stream};
}

// Counter (step, a, b): the step fills the first two words.
[[nodiscard]] constexpr PhiloxCounter philox_counter(std::uint64_t step, std::uint32_t a, std::uint32_t b) noexcept {
    return {static_cast<std::uint32_t>(step), static_cast<std::uint32_t>(step >> 32U), a, b};
}

// Uniform in (0, 1]: 53 bits from two words, shifted by half a step so that 0 never occurs.
[[nodiscard]] inline double open_unit(std::uint32_t high, std::uint32_t low) noexcept {
    const std::uint64_t bits = ((static_cast<std::uint64_t>(high) << 32U) | low) >> 11U;
    return (static_cast<double>(bits) + 0.5) * 0x1.0p-53;
}

// Two independent standard normals from one block (Box-Muller).
[[nodiscard]] inline std::array<double, 2> normal_pair(const PhiloxCounter& block) noexcept {
    const double radius = std::sqrt(-2.0 * std::log(open_unit(block[0], block[1])));
    const double angle = 2.0 * std::numbers::pi * open_unit(block[2], block[3]);
    return {radius * std::cos(angle), radius * std::sin(angle)};
}

}  // namespace mnemo::rng

#pragma once

#include <cstdint>

namespace mnemo::rng {

// PCG32 (O'Neill 2014, XSH-RR output): 64-bit state and 2^63 selectable streams. The whole state is
// two integers, so a checkpoint can store and restore it exactly.
class Pcg32 {
public:
    Pcg32() noexcept { seed(0, 0); }
    Pcg32(std::uint64_t seed_value, std::uint64_t stream) noexcept { seed(seed_value, stream); }

    void seed(std::uint64_t seed_value, std::uint64_t stream) noexcept {
        state_ = 0;
        increment_ = (stream << 1U) | 1U;
        (void)next_u32();
        state_ += seed_value;
        (void)next_u32();
    }

    [[nodiscard]] std::uint32_t next_u32() noexcept {
        const std::uint64_t old = state_;
        state_ = old * 6364136223846793005ULL + increment_;
        const auto xorshifted = static_cast<std::uint32_t>(((old >> 18U) ^ old) >> 27U);
        const auto rotation = static_cast<std::uint32_t>(old >> 59U);
        return (xorshifted >> rotation) | (xorshifted << ((32U - rotation) & 31U));
    }

    // Uniform double in [0, 1) carrying 53 random bits.
    [[nodiscard]] double next_unit() noexcept {
        const std::uint64_t high = next_u32();
        const std::uint64_t low = next_u32();
        return static_cast<double>(((high << 32U) | low) >> 11U) * 0x1.0p-53;
    }

    [[nodiscard]] std::uint64_t state() const noexcept { return state_; }
    [[nodiscard]] std::uint64_t increment() const noexcept { return increment_; }

    void restore(std::uint64_t state_value, std::uint64_t increment_value) noexcept {
        state_ = state_value;
        increment_ = increment_value | 1U;
    }

private:
    std::uint64_t state_ = 0;
    std::uint64_t increment_ = 1;
};

}  // namespace mnemo::rng

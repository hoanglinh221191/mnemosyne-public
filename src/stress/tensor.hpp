#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace mnemo::stress {

// A 3x3 tensor with x, y, z = 0, 1, 2; component ab is value[3 a + b].
struct Tensor {
    std::array<double, 9> value{};

    [[nodiscard]] double operator()(std::size_t a, std::size_t b) const noexcept { return value[3 * a + b]; }
    [[nodiscard]] double& operator()(std::size_t a, std::size_t b) noexcept { return value[3 * a + b]; }

    Tensor& operator+=(const Tensor& other) noexcept {
        for (std::size_t k = 0; k < value.size(); ++k) {
            value[k] += other.value[k];
        }
        return *this;
    }

    [[nodiscard]] bool operator==(const Tensor&) const = default;
};

[[nodiscard]] inline Tensor scaled(const Tensor& tensor, double factor) noexcept {
    Tensor result;
    for (std::size_t k = 0; k < result.value.size(); ++k) {
        result.value[k] = factor * tensor.value[k];
    }
    return result;
}

// w += s (x) g.
inline void add_outer(Tensor& w, double sx, double sy, double sz, double gx, double gy, double gz) noexcept {
    w.value[0] += sx * gx;
    w.value[1] += sx * gy;
    w.value[2] += sx * gz;
    w.value[3] += sy * gx;
    w.value[4] += sy * gy;
    w.value[5] += sy * gz;
    w.value[6] += sz * gx;
    w.value[7] += sz * gy;
    w.value[8] += sz * gz;
}

// The virial of a term that depends on a separation s through U(s): w -= s (x) dU/ds. Summed over every
// separation of every term it gives W = sum_i r_i (x) F_i with positions made continuous within each term, and
// W_ab = -dU/d(eps_ba) for the affine deformation r -> (I + eps) r of every separation (docs/stress.md).
inline void add_separation_virial(Tensor& w, double sx, double sy, double sz, double gx, double gy,
                                  double gz) noexcept {
    w.value[0] -= sx * gx;
    w.value[1] -= sx * gy;
    w.value[2] -= sx * gz;
    w.value[3] -= sy * gx;
    w.value[4] -= sy * gy;
    w.value[5] -= sy * gz;
    w.value[6] -= sz * gx;
    w.value[7] -= sz * gy;
    w.value[8] -= sz * gz;
}

// The symmetric part as six numbers: xx, yy, zz, xy, xz, yz.
[[nodiscard]] inline std::array<double, 6> symmetric_part(const Tensor& t) noexcept {
    return {t.value[0],
            t.value[4],
            t.value[8],
            0.5 * (t.value[1] + t.value[3]),
            0.5 * (t.value[2] + t.value[6]),
            0.5 * (t.value[5] + t.value[7])};
}

// The DPD pair impulses of the steps since the sum was last taken: over every step's thermostat sweep and every
// pair (i, j) it updates, r_ij (x) dp_ij, with r_ij = r_i - r_j and dp_ij the impulse on i (j gets -dp_ij).
// Divided by the volume and the time those steps span, it is the DPD part of the momentum flux.
struct ImpulseSum {
    Tensor virial;
    std::uint64_t steps = 0;

    [[nodiscard]] bool operator==(const ImpulseSum&) const = default;
};

}  // namespace mnemo::stress

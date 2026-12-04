#pragma once

#include <cmath>
#include <stdexcept>

namespace mnemo::core {

// Orthorhombic periodic box, edges along x, y and z, in reduced units (sigma).
// Positions are never wrapped into the box: every displacement goes through minimum_image(), so a
// chain stays continuous in the stored coordinates and unwrapped positions come for free.
struct Box {
    double lx = 0.0;
    double ly = 0.0;
    double lz = 0.0;
    double inv_lx = 0.0;
    double inv_ly = 0.0;
    double inv_lz = 0.0;

    [[nodiscard]] static Box orthorhombic(double edge_x, double edge_y, double edge_z) {
        const auto valid = [](double edge) { return edge > 0.0 && std::isfinite(edge); };
        if (!valid(edge_x) || !valid(edge_y) || !valid(edge_z)) {
            throw std::invalid_argument("box edges must be positive and finite");
        }
        return {edge_x, edge_y, edge_z, 1.0 / edge_x, 1.0 / edge_y, 1.0 / edge_z};
    }

    [[nodiscard]] static Box cubic(double edge) { return orthorhombic(edge, edge, edge); }

    [[nodiscard]] double volume() const noexcept { return lx * ly * lz; }

    [[nodiscard]] bool operator==(const Box&) const = default;
};

// Nearest integer of x for |x| < 2^51, halves to even: the same result as std::nearbyint in the default
// rounding mode (and as the SIMD kernels' round instruction), without a library call. Adding 1.5 * 2^52
// pushes x into the range where the spacing of doubles is 1, which drops the fraction.
[[nodiscard]] inline double round_to_integer(double x) noexcept {
    constexpr double kShift = 0x1.8p52;
    return (x + kShift) - kShift;
}

// Displacement d along an edge of the given length, mapped to its nearest periodic image.
// d / length is taken as d * inverse_length, the way the SIMD kernels do it.
[[nodiscard]] inline double minimum_image(double d, double length, double inverse_length) noexcept {
    return d - length * round_to_integer(d * inverse_length);
}

}  // namespace mnemo::core

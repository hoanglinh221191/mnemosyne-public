#pragma once

#include <cmath>
#include <cstddef>

#include "core/state.hpp"

namespace mnemo::stickers {

struct Vec3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};

[[nodiscard]] inline Vec3 operator+(Vec3 a, Vec3 b) noexcept { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
[[nodiscard]] inline Vec3 operator-(Vec3 a, Vec3 b) noexcept { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
[[nodiscard]] inline Vec3 operator-(Vec3 a) noexcept { return {-a.x, -a.y, -a.z}; }
[[nodiscard]] inline Vec3 operator*(double s, Vec3 a) noexcept { return {s * a.x, s * a.y, s * a.z}; }
[[nodiscard]] inline double dot(Vec3 a, Vec3 b) noexcept { return a.x * b.x + a.y * b.y + a.z * b.z; }

// r_j - r_i through the minimum image.
[[nodiscard]] inline Vec3 separation(const core::State& state, std::size_t i, std::size_t j) noexcept {
    const core::Box& box = state.box;
    return {core::minimum_image(state.x[j] - state.x[i], box.lx, box.inv_lx),
            core::minimum_image(state.y[j] - state.y[i], box.ly, box.inv_ly),
            core::minimum_image(state.z[j] - state.z[i], box.lz, box.inv_lz)};
}

// unit = v / s with s = sqrt(v.v + delta^2): a direction that stays smooth as v shrinks.
struct Regularized {
    Vec3 v;
    Vec3 unit;
    double inverse_s = 0.0;
};

[[nodiscard]] inline Regularized regularize(Vec3 v, double delta2) noexcept {
    const double inverse_s = 1.0 / std::sqrt(dot(v, v) + delta2);
    return {v, inverse_s * v, inverse_s};
}

// For a function f(unit): df/dv = (g - v (v.g) / s^2) / s, where g = df/dunit.
[[nodiscard]] inline Vec3 pull_back(const Regularized& r, Vec3 g) noexcept {
    return r.inverse_s * (g - (dot(r.v, g) * r.inverse_s * r.inverse_s) * r.v);
}

inline void add_force(core::State& state, std::size_t bead, Vec3 force) noexcept {
    state.fx[bead] += force.x;
    state.fy[bead] += force.y;
    state.fz[bead] += force.z;
}

}  // namespace mnemo::stickers

#include "md/strain.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace mnemo::md {
namespace {

std::size_t checked_axis(int axis) {
    if (axis < 0 || axis > 2) {
        throw std::invalid_argument("the axis of a step strain must be 0, 1 or 2 (x, y or z)");
    }
    return static_cast<std::size_t>(axis);
}

}  // namespace

std::array<double, 3> StepStrain::stretch() const {
    const std::size_t a = checked_axis(axis);
    const double across = std::exp(-0.5 * hencky);
    std::array<double, 3> f{across, across, across};
    f[a] = std::exp(hencky);
    return f;
}

std::array<double, 3> StepStrain::inverse_stretch() const {
    const std::size_t a = checked_axis(axis);
    const double across = std::exp(0.5 * hencky);
    std::array<double, 3> f{across, across, across};
    f[a] = std::exp(-hencky);
    return f;
}

core::Box strained_box(const core::Box& box, const StepStrain& strain) {
    const std::array<double, 3> f = strain.stretch();
    return core::Box::orthorhombic(f[0] * box.lx, f[1] * box.ly, f[2] * box.lz);
}

void apply_step_strain(core::State& state, const StepStrain& strain) {
    const std::array<double, 3> f = strain.stretch();
    const std::array<double, 3> g = strain.inverse_stretch();
    state.box = strained_box(state.box, strain);
    for (std::size_t i = 0; i < state.size(); ++i) {
        state.x[i] *= f[0];
        state.y[i] *= f[1];
        state.z[i] *= f[2];
        state.vx[i] *= g[0];
        state.vy[i] *= g[1];
        state.vz[i] *= g[2];
    }
}

}  // namespace mnemo::md

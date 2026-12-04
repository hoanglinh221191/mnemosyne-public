#pragma once

#include <array>

#include "core/box.hpp"
#include "core/state.hpp"

namespace mnemo::md {

// A step strain (docs/stress.md, "Step strain"): the volume-preserving extension by the Hencky strain E along one
// axis a, F = diag(e^E, e^(-E/2), e^(-E/2)) in the order a and the two other axes, so det F = 1 and the box stays
// orthorhombic. A run started -from a checkpoint with -strain-hencky applies it once, before its first step.
struct StepStrain {
    int axis = 0;         // 0, 1, 2: x, y, z
    double hencky = 0.0;  // E; 0 is no strain

    [[nodiscard]] bool active() const noexcept { return hencky != 0.0; }
    // The diagonal of F along x, y and z. Throws std::invalid_argument for an axis other than 0, 1 or 2.
    [[nodiscard]] std::array<double, 3> stretch() const;
    // The diagonal of F^-T = F^-1: e^-E along the axis, e^(E/2) across it.
    [[nodiscard]] std::array<double, 3> inverse_stretch() const;
};

// The box F gives: each edge times the stretch along it.
[[nodiscard]] core::Box strained_box(const core::Box& box, const StepStrain& strain);

// Applies F to a state:
// - the box edges and the unwrapped positions times F, so that every minimum-image separation, across the boundary
//   too, maps to F s;
// - the velocities times F^-T, the canonical map that keeps the momenta conjugate to the scaled positions s = F^-1 r
//   (the impulse of an SLLOD step strain). The step-strain response is then the autocorrelation of the stress of the
//   Hamiltonian at every lag (docs/stress.md); with the velocities kept it would be a cross-correlation with the
//   configurational stress alone.
// The total momentum stays zero when it was. Forces are left as they are: the caller computes them again.
void apply_step_strain(core::State& state, const StepStrain& strain);

}  // namespace mnemo::md

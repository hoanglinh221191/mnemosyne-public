#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

#include "core/state.hpp"

namespace mnemo::md {

// Every bead has the same mass in this model.
[[nodiscard]] double kinetic_energy(const core::State& state, double mass) noexcept;
[[nodiscard]] std::array<double, 3> total_momentum(const core::State& state, double mass) noexcept;

// 2 E_kin / dof, with k_B = 1.
[[nodiscard]] double kinetic_temperature(double kinetic, std::size_t degrees_of_freedom) noexcept;

// Gaussian velocities at k_B T = kt from the Philox velocity stream of `seed`, with the centre-of-mass
// motion removed and then scaled so that 2 E_kin / (3N - 3) = kt exactly. Needs at least 2 beads.
void assign_maxwell_boltzmann(core::State& state, double mass, double kt, std::uint64_t seed);

}  // namespace mnemo::md

#include "md/velocities.hpp"

#include <cmath>
#include <stdexcept>

#include "rng/philox.hpp"

namespace mnemo::md {
namespace {

constexpr std::uint32_t kVelocityStream = 0x56454C31U;  // "VEL1"

}  // namespace

double kinetic_energy(const core::State& state, double mass) noexcept {
    double sum = 0.0;
    for (std::size_t i = 0; i < state.size(); ++i) {
        sum += state.vx[i] * state.vx[i] + state.vy[i] * state.vy[i] + state.vz[i] * state.vz[i];
    }
    return 0.5 * mass * sum;
}

std::array<double, 3> total_momentum(const core::State& state, double mass) noexcept {
    std::array<double, 3> momentum{0.0, 0.0, 0.0};
    for (std::size_t i = 0; i < state.size(); ++i) {
        momentum[0] += state.vx[i];
        momentum[1] += state.vy[i];
        momentum[2] += state.vz[i];
    }
    for (double& component : momentum) {
        component *= mass;
    }
    return momentum;
}

double kinetic_temperature(double kinetic, std::size_t degrees_of_freedom) noexcept {
    return degrees_of_freedom == 0 ? 0.0 : 2.0 * kinetic / static_cast<double>(degrees_of_freedom);
}

void assign_maxwell_boltzmann(core::State& state, double mass, double kt, std::uint64_t seed) {
    const std::size_t beads = state.size();
    if (beads < 2) {
        throw std::invalid_argument("Maxwell-Boltzmann velocities need at least 2 beads");
    }
    if (!(mass > 0.0) || !(kt > 0.0)) {
        throw std::invalid_argument("Maxwell-Boltzmann velocities need a positive mass and k_B T");
    }
    const rng::PhiloxKey key = rng::philox_key(seed, kVelocityStream);
    const double spread = std::sqrt(kt / mass);
    for (std::size_t i = 0; i < beads; ++i) {
        const auto bead = static_cast<std::uint32_t>(i);
        const auto first = rng::normal_pair(rng::philox4x32_10(rng::philox_counter(0, bead, 0), key));
        const auto second = rng::normal_pair(rng::philox4x32_10(rng::philox_counter(0, bead, 1), key));
        state.vx[i] = spread * first[0];
        state.vy[i] = spread * first[1];
        state.vz[i] = spread * second[0];
    }

    const std::array<double, 3> momentum = total_momentum(state, mass);
    const double inverse_total_mass = 1.0 / (mass * static_cast<double>(beads));
    for (std::size_t i = 0; i < beads; ++i) {
        state.vx[i] -= momentum[0] * inverse_total_mass;
        state.vy[i] -= momentum[1] * inverse_total_mass;
        state.vz[i] -= momentum[2] * inverse_total_mass;
    }

    const double target = 0.5 * kt * static_cast<double>(3 * beads - 3);
    const double scale = std::sqrt(target / kinetic_energy(state, mass));
    for (std::size_t i = 0; i < beads; ++i) {
        state.vx[i] *= scale;
        state.vy[i] *= scale;
        state.vz[i] *= scale;
    }
}

}  // namespace mnemo::md

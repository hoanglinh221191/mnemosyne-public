#include "md/thermostat.hpp"

#include <cmath>
#include <numbers>

#include "rng/philox.hpp"

namespace mnemo::md {
namespace {

constexpr std::uint32_t kDpdStream = 0x44504431U;       // "DPD1"
constexpr std::uint32_t kLangevinStream = 0x4C414E31U;  // "LAN1"
constexpr std::uint32_t kZoneStream = 0x5A4F4E31U;      // "ZON1"

}  // namespace

double dpd_sweep(core::State& state, const forces::NeighborList& list, const IntegratorParams& params,
                 std::uint64_t seed, std::uint64_t step, stress::Tensor* impulse_virial) noexcept {
    const core::Box& box = state.box;
    const rng::PhiloxKey key = rng::philox_key(seed, kDpdStream);
    const double cutoff2 = params.dpd_cutoff * params.dpd_cutoff;
    const double inverse_cutoff = 1.0 / params.dpd_cutoff;
    const double reduced_mass = 0.5 * params.mass;
    const double rate_per_weight = params.gamma / reduced_mass;
    const double thermal_spread = std::sqrt(params.kt / reduced_mass);
    const double velocity_per_impulse = 1.0 / params.mass;
    // With the step weight every pair has the same rate, so its decay and noise amplitude are set once;
    // the expressions are those of the per-pair branch, so the result is the same bit for bit.
    const double step_rate_dt = rate_per_weight * params.dt;
    const double step_decay = std::exp(-step_rate_dt);
    const double step_noise = thermal_spread * std::sqrt(-std::expm1(-2.0 * step_rate_dt));
    const std::vector<std::uint32_t>& offsets = list.offsets();
    const std::vector<std::uint32_t>& neighbors = list.neighbors();

    double kinetic_change = 0.0;
    for (std::size_t i = 0; i < state.size(); ++i) {
        for (std::uint32_t k = offsets[i]; k < offsets[i + 1]; ++k) {
            const std::uint32_t j = neighbors[k];
            if (j <= i) {
                continue;
            }
            const double dx = core::minimum_image(state.x[i] - state.x[j], box.lx, box.inv_lx);
            const double dy = core::minimum_image(state.y[i] - state.y[j], box.ly, box.inv_ly);
            const double dz = core::minimum_image(state.z[i] - state.z[j], box.lz, box.inv_lz);
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (!(r2 < cutoff2)) {
                continue;
            }
            const double r = std::sqrt(r2);
            const double ex = dx / r;
            const double ey = dy / r;
            const double ez = dz / r;
            double decay = step_decay;
            double noise = step_noise;
            if (params.dpd_weight == DpdWeight::kLinear) {
                const double w_r = 1.0 - r * inverse_cutoff;
                const double rate_dt = rate_per_weight * (w_r * w_r) * params.dt;  // w_D = (1 - r / r_c)^2
                decay = std::exp(-rate_dt);
                noise = thermal_spread * std::sqrt(-std::expm1(-2.0 * rate_dt));
            }
            const double u = ex * (state.vx[i] - state.vx[j]) + ey * (state.vy[i] - state.vy[j]) +
                             ez * (state.vz[i] - state.vz[j]);
            const double xi = rng::normal_pair(
                rng::philox4x32_10(rng::philox_counter(step, static_cast<std::uint32_t>(i), j), key))[0];
            const double u_new = u * decay + noise * xi;
            const double dv = reduced_mass * (u_new - u) * velocity_per_impulse;
            state.vx[i] += dv * ex;
            state.vy[i] += dv * ey;
            state.vz[i] += dv * ez;
            state.vx[j] -= dv * ex;
            state.vy[j] -= dv * ey;
            state.vz[j] -= dv * ez;
            kinetic_change += 0.5 * reduced_mass * (u_new * u_new - u * u);
            if (impulse_virial != nullptr) {
                // dp_i = m dv e_ij moves momentum from j to i across every plane between them.
                const double impulse = params.mass * dv;
                stress::add_outer(*impulse_virial, dx, dy, dz, impulse * ex, impulse * ey, impulse * ez);
            }
        }
    }
    return kinetic_change;
}

double langevin_step(core::State& state, const IntegratorParams& params, std::uint64_t seed,
                     std::uint64_t step) noexcept {
    const rng::PhiloxKey key = rng::philox_key(seed, kLangevinStream);
    const double decay = std::exp(-params.gamma * params.dt);
    const double spread = std::sqrt(-std::expm1(-2.0 * params.gamma * params.dt) * params.kt / params.mass);
    double before = 0.0;
    double after = 0.0;
    for (std::size_t i = 0; i < state.size(); ++i) {
        const auto bead = static_cast<std::uint32_t>(i);
        const auto first = rng::normal_pair(rng::philox4x32_10(rng::philox_counter(step, bead, 0), key));
        const auto second = rng::normal_pair(rng::philox4x32_10(rng::philox_counter(step, bead, 1), key));
        before += state.vx[i] * state.vx[i] + state.vy[i] * state.vy[i] + state.vz[i] * state.vz[i];
        state.vx[i] = decay * state.vx[i] + spread * first[0];
        state.vy[i] = decay * state.vy[i] + spread * first[1];
        state.vz[i] = decay * state.vz[i] + spread * second[0];
        after += state.vx[i] * state.vx[i] + state.vy[i] * state.vy[i] + state.vz[i] * state.vz[i];
    }
    return 0.5 * params.mass * (after - before);
}

namespace {

// The offset of z from c on the period lz, in [-lz/2, lz/2].
double wrapped(double offset, double lz) noexcept {
    return offset - lz * std::nearbyint(offset / lz);
}

// The centre plane as the pair (c, shift): bead i lies at wrapped(z_i - c) - shift from it.
struct CentrePlane {
    double circular = 0.0;
    double shift = 0.0;
};

CentrePlane centre_plane(const core::State& state) noexcept {
    const std::size_t beads = state.size();
    if (beads == 0) {
        return {};
    }
    const double lz = state.box.lz;
    const double wave = 2.0 * std::numbers::pi / lz;
    double sines = 0.0;
    double cosines = 0.0;
    for (std::size_t i = 0; i < beads; ++i) {
        sines += std::sin(wave * state.z[i]);
        cosines += std::cos(wave * state.z[i]);
    }
    CentrePlane plane;
    plane.circular = std::atan2(sines, cosines) / wave;
    double offsets = 0.0;
    for (std::size_t i = 0; i < beads; ++i) {
        offsets += wrapped(state.z[i] - plane.circular, lz);
    }
    plane.shift = offsets / static_cast<double>(beads);
    return plane;
}

}  // namespace

namespace {

// The same pair for one axis of a compact body (a droplet): bead i lies at wrapped(c_i - circular) - shift from
// the body's centre on that axis.
CentrePlane centre_axis(const core::AlignedVector<double>& coordinate, double length) noexcept {
    const std::size_t beads = coordinate.size();
    if (beads == 0) {
        return {};
    }
    const double wave = 2.0 * std::numbers::pi / length;
    double sines = 0.0;
    double cosines = 0.0;
    for (std::size_t i = 0; i < beads; ++i) {
        sines += std::sin(wave * coordinate[i]);
        cosines += std::cos(wave * coordinate[i]);
    }
    CentrePlane axis;
    axis.circular = std::atan2(sines, cosines) / wave;
    double offsets = 0.0;
    for (std::size_t i = 0; i < beads; ++i) {
        offsets += wrapped(coordinate[i] - axis.circular, length);
    }
    axis.shift = offsets / static_cast<double>(beads);
    return axis;
}

double zone_sphere_step(core::State& state, const IntegratorParams& params, std::uint64_t seed,
                        std::uint64_t step) noexcept {
    const CentrePlane cx = centre_axis(state.x, state.box.lx);
    const CentrePlane cy = centre_axis(state.y, state.box.ly);
    const CentrePlane cz = centre_axis(state.z, state.box.lz);
    const double boundary = params.zone_half - params.zone_depth;
    const double boundary2 = boundary * boundary;
    const rng::PhiloxKey key = rng::philox_key(seed, kZoneStream);
    const double decay = std::exp(-params.zone_gamma * params.dt);
    const double spread = std::sqrt(-std::expm1(-2.0 * params.zone_gamma * params.dt) * params.kt / params.mass);
    double before = 0.0;
    double after = 0.0;
    for (std::size_t i = 0; i < state.size(); ++i) {
        const double dx = wrapped(state.x[i] - cx.circular, state.box.lx) - cx.shift;
        const double dy = wrapped(state.y[i] - cy.circular, state.box.ly) - cy.shift;
        const double dz = wrapped(state.z[i] - cz.circular, state.box.lz) - cz.shift;
        const bool in_core = dx * dx + dy * dy + dz * dz < boundary2;
        if (in_core == params.zone_surface) {
            continue;
        }
        const auto bead = static_cast<std::uint32_t>(i);
        const auto first = rng::normal_pair(rng::philox4x32_10(rng::philox_counter(step, bead, 0), key));
        const auto second = rng::normal_pair(rng::philox4x32_10(rng::philox_counter(step, bead, 1), key));
        before += state.vx[i] * state.vx[i] + state.vy[i] * state.vy[i] + state.vz[i] * state.vz[i];
        state.vx[i] = decay * state.vx[i] + spread * first[0];
        state.vy[i] = decay * state.vy[i] + spread * first[1];
        state.vz[i] = decay * state.vz[i] + spread * second[0];
        after += state.vx[i] * state.vx[i] + state.vy[i] * state.vy[i] + state.vz[i] * state.vz[i];
    }
    return 0.5 * params.mass * (after - before);
}

}  // namespace

double slab_centre_z(const core::State& state) noexcept {
    const CentrePlane plane = centre_plane(state);
    return plane.circular + plane.shift;
}

double zone_langevin_step(core::State& state, const IntegratorParams& params, std::uint64_t seed,
                          std::uint64_t step) noexcept {
    if (!(params.zone_gamma > 0.0) || state.size() == 0) {
        return 0.0;
    }
    if (params.zone_sphere) {
        return zone_sphere_step(state, params, seed, step);
    }
    const CentrePlane plane = centre_plane(state);
    const double boundary = params.zone_half - params.zone_depth;
    const double lz = state.box.lz;
    const rng::PhiloxKey key = rng::philox_key(seed, kZoneStream);
    const double decay = std::exp(-params.zone_gamma * params.dt);
    const double spread = std::sqrt(-std::expm1(-2.0 * params.zone_gamma * params.dt) * params.kt / params.mass);
    double before = 0.0;
    double after = 0.0;
    for (std::size_t i = 0; i < state.size(); ++i) {
        const double distance = std::abs(wrapped(state.z[i] - plane.circular, lz) - plane.shift);
        const bool in_core = distance < boundary;
        if (in_core == params.zone_surface) {
            continue;
        }
        const auto bead = static_cast<std::uint32_t>(i);
        const auto first = rng::normal_pair(rng::philox4x32_10(rng::philox_counter(step, bead, 0), key));
        const auto second = rng::normal_pair(rng::philox4x32_10(rng::philox_counter(step, bead, 1), key));
        before += state.vx[i] * state.vx[i] + state.vy[i] * state.vy[i] + state.vz[i] * state.vz[i];
        state.vx[i] = decay * state.vx[i] + spread * first[0];
        state.vy[i] = decay * state.vy[i] + spread * first[1];
        state.vz[i] = decay * state.vz[i] + spread * second[0];
        after += state.vx[i] * state.vx[i] + state.vy[i] * state.vy[i] + state.vz[i] * state.vz[i];
    }
    return 0.5 * params.mass * (after - before);
}

}  // namespace mnemo::md

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <format>
#include <stdexcept>
#include <vector>

#include "core/state.hpp"
#include "exec/executor.hpp"
#include "forces/force_field.hpp"
#include "forces/neighbor_list.hpp"
#include "md/integrator.hpp"
#include "md/params.hpp"
#include "md/thermostat.hpp"
#include "md/velocities.hpp"
#include "model/lattice_init.hpp"
#include "model/topology.hpp"
#include "rng/philox.hpp"
#include "simd/isa.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"

namespace mnemo {
namespace {

struct Melt {
    model::Topology topology;
    core::State state;
    std::vector<std::uint8_t> motif_state;
};

// 16 chains of 32 beads on a jittered lattice at density 0.85, with Maxwell-Boltzmann velocities at kT = 1.
Melt melt(std::uint64_t seed) {
    Melt system{model::make_uniform_topology(16, {32, 4, 4}), {}, {}};
    system.state = model::make_lattice_state(system.topology, 0.85, 0.05, seed);
    system.motif_state.assign(system.topology.motif_count(), 0);
    md::assign_maxwell_boltzmann(system.state, 1.0, 1.0, seed);
    return system;
}

forces::ForceFieldParams field_params() {
    forces::ForceFieldParams params;
    params.bend = {.kappa_spacer = 0.5, .kappa_d = 1.0, .kappa_o = 3.0, .delta = 0.1};
    return params;
}

md::IntegratorParams integrator_params(md::Thermostat thermostat, double dt) {
    md::IntegratorParams params;
    params.thermostat = thermostat;
    params.dt = dt;
    return params;
}

// Runs `steps` steps and calls observe(state, energy) after each.
template <class Observer>
void run(Melt& system, const md::IntegratorParams& params, std::size_t steps, std::size_t threads,
         Observer&& observe) {
    exec::Executor executor(threads);
    const double list_cutoff = params.thermostat == md::Thermostat::kDpd ? params.dpd_cutoff : 0.0;
    forces::ForceField field(system.topology, field_params(), simd::best_isa(simd::detect_cpu_features()),
                             list_cutoff);
    md::Integrator integrator(field, params, 99);
    (void)integrator.prime(system.state, system.motif_state, executor);
    for (std::size_t step = 0; step < steps; ++step) {
        const forces::EnergyTerms energy = integrator.step(system.state, system.motif_state, executor);
        observe(system.state, energy, integrator);
    }
}

// Kinetic temperature averaged over steps 1001-3000 of four runs from different seeds. One 10 tau0 window
// of this 512-bead melt scatters by about 2 % from run to run, more than its block error suggests.
double mean_temperature(md::Thermostat thermostat) {
    double sum = 0.0;
    std::size_t samples = 0;
    for (const std::uint64_t seed : {8U, 18U, 28U, 38U}) {
        Melt system = melt(seed);
        const std::size_t beads = system.state.size();
        const std::size_t dof = thermostat == md::Thermostat::kLangevin ? 3 * beads : 3 * beads - 3;
        std::size_t step = 0;
        run(system, integrator_params(thermostat, 0.005), 3000, 1,
            [&](const core::State& state, const forces::EnergyTerms&, const md::Integrator&) {
                if (++step > 1000) {
                    sum += md::kinetic_temperature(md::kinetic_energy(state, 1.0), dof);
                    ++samples;
                }
            });
    }
    return sum / static_cast<double>(samples);
}

}  // namespace

MNEMO_TEST(philox_matches_known_answers) {
    // Random123 known-answer vectors for philox4x32-10.
    CHECK(rng::philox4x32_10({0, 0, 0, 0}, {0, 0}) ==
          (rng::PhiloxCounter{0x6627e8d5U, 0xe169c58dU, 0xbc57ac4cU, 0x9b00dbd8U}));
    CHECK(rng::philox4x32_10({0xffffffffU, 0xffffffffU, 0xffffffffU, 0xffffffffU}, {0xffffffffU, 0xffffffffU}) ==
          (rng::PhiloxCounter{0x408f276dU, 0x41c83b0eU, 0xa20bc7c6U, 0x6d5451fdU}));
    CHECK(rng::philox4x32_10({0x243f6a88U, 0x85a308d3U, 0x13198a2eU, 0x03707344U}, {0xa4093822U, 0x299f31d0U}) ==
          (rng::PhiloxCounter{0xd16cfe09U, 0x94fdccebU, 0x5001e420U, 0x24126ea1U}));
}

MNEMO_TEST(philox_normals_are_standard) {
    const rng::PhiloxKey key = rng::philox_key(2026, 7);
    constexpr std::uint32_t kBlocks = 100000;
    double sum = 0.0;
    double sum2 = 0.0;
    double sum4 = 0.0;
    for (std::uint32_t k = 0; k < kBlocks; ++k) {
        for (const double z : rng::normal_pair(rng::philox4x32_10(rng::philox_counter(k, 3, 5), key))) {
            sum += z;
            sum2 += z * z;
            sum4 += z * z * z * z;
        }
    }
    const double n = 2.0 * kBlocks;
    test::note(std::format("mean {:.4f}, variance {:.4f}, fourth moment {:.4f}", sum / n, sum2 / n, sum4 / n));
    CHECK(std::abs(sum / n) < 0.01);
    CHECK(std::abs(sum2 / n - 1.0) < 0.01);
    CHECK(std::abs(sum4 / n - 3.0) < 0.07);
}

MNEMO_TEST(maxwell_boltzmann_start_has_the_set_temperature) {
    const model::Topology topology = model::make_uniform_topology(128, {32, 4, 4});
    core::State state = model::make_lattice_state(topology, 0.85, 0.05, 1);
    md::assign_maxwell_boltzmann(state, 1.0, 1.3, 42);
    const std::size_t dof = 3 * state.size() - 3;
    CHECK_NEAR(md::kinetic_temperature(md::kinetic_energy(state, 1.0), dof), 1.3, 1e-12);
    for (const double p : md::total_momentum(state, 1.0)) {
        CHECK(std::abs(p) < 1e-10);
    }
}

MNEMO_TEST(dpd_pair_update_keeps_momentum_and_relaxes_to_kt_over_mu) {
    core::State state;
    state.box = core::Box::cubic(20.0);
    state.resize(2);
    state.x = {10.0, 10.6};
    state.y = {10.0, 10.8};
    state.z = {10.0, 10.0};  // distance 1.0 along (0.6, 0.8, 0)
    state.vx = {0.3, -0.1};
    state.vy = {-0.2, 0.4};
    state.vz = {0.5, 0.2};
    forces::NeighborList list(1.2, 0.0);
    list.build(state);
    md::IntegratorParams params = integrator_params(md::Thermostat::kDpd, 0.05);
    params.kt = 1.0;
    params.gamma = 1.0;

    const double ex = 0.6;
    const double ey = 0.8;
    const auto momentum = [&] {
        return std::array<double, 3>{state.vx[0] + state.vx[1], state.vy[0] + state.vy[1], state.vz[0] + state.vz[1]};
    };
    const auto perpendicular = [&] {  // relative velocity components normal to the pair axis
        const double rx = state.vx[0] - state.vx[1];
        const double ry = state.vy[0] - state.vy[1];
        const double rz = state.vz[0] - state.vz[1];
        return std::array<double, 2>{-ey * rx + ex * ry, rz};
    };
    const std::array<double, 3> p0 = momentum();
    const std::array<double, 2> n0 = perpendicular();
    constexpr std::uint64_t kSweeps = 200000;
    double sum = 0.0;
    double sum2 = 0.0;
    for (std::uint64_t step = 0; step < kSweeps; ++step) {
        (void)md::dpd_sweep(state, list, params, 3, step);
        const double u = ex * (state.vx[0] - state.vx[1]) + ey * (state.vy[0] - state.vy[1]);
        sum += u;
        sum2 += u * u;
    }
    const std::array<double, 3> p1 = momentum();
    const std::array<double, 2> n1 = perpendicular();
    for (int axis = 0; axis < 3; ++axis) {
        CHECK(std::abs(p1[static_cast<std::size_t>(axis)] - p0[static_cast<std::size_t>(axis)]) < 1e-12);
    }
    CHECK(std::abs(n1[0] - n0[0]) < 1e-11);
    CHECK(std::abs(n1[1] - n0[1]) < 1e-11);
    const double mean = sum / kSweeps;
    const double variance = sum2 / kSweeps - mean * mean;
    test::note(std::format("<u> = {:.4f}, <u^2> = {:.4f} (kT / mu = 2)", mean, variance));
    CHECK(std::abs(mean) < 0.06);
    CHECK(std::abs(variance / 2.0 - 1.0) < 0.05);
}

MNEMO_TEST(langevin_o_step_relaxes_velocities_to_kt) {
    // Without forces the O step alone is an exact Ornstein-Uhlenbeck update: <v^2> -> kT / m per component.
    core::State state;
    state.box = core::Box::cubic(10.0);
    state.resize(4);
    md::IntegratorParams params = integrator_params(md::Thermostat::kLangevin, 0.05);
    params.kt = 1.7;
    params.mass = 2.0;
    double sum2 = 0.0;
    std::size_t samples = 0;
    for (std::uint64_t step = 0; step < 100000; ++step) {
        (void)md::langevin_step(state, params, 4, step);
        if (step >= 200) {
            for (std::size_t i = 0; i < 4; ++i) {
                sum2 += state.vx[i] * state.vx[i] + state.vy[i] * state.vy[i] + state.vz[i] * state.vz[i];
                samples += 3;
            }
        }
    }
    const double variance = sum2 / static_cast<double>(samples);
    test::note(std::format("<v^2> = {:.4f} (kT / m = 0.85)", variance));
    CHECK(std::abs(variance / 0.85 - 1.0) < 0.02);
}

MNEMO_TEST(nve_energy_error_scales_with_dt_squared) {
    const auto worst_drift = [](double dt) {
        Melt system = melt(5);
        double first = 0.0;
        double worst = 0.0;
        bool have_first = false;
        const auto steps = static_cast<std::size_t>(std::llround(0.4 / dt));
        run(system, integrator_params(md::Thermostat::kNone, dt), steps, 1,
            [&](const core::State& state, const forces::EnergyTerms& energy, const md::Integrator&) {
                const double total = md::kinetic_energy(state, 1.0) + energy.total();
                if (!have_first) {
                    first = total;
                    have_first = true;
                }
                worst = test::worst_of(worst, std::abs(total - first));
            });
        return worst / static_cast<double>(system.state.size());
    };
    const double coarse = worst_drift(0.004);
    const double fine = worst_drift(0.002);
    test::note(std::format("max |E - E0| per bead: {:.3e} at dt 0.004, {:.3e} at dt 0.002, ratio {:.2f}", coarse,
                           fine, coarse / fine));
    // Velocity Verlet: the error is bounded and second order. Its size, ~1e-2 per bead at dt 0.004, comes
    // from the bond vibration (omega ~ 42 / tau0 for FENE plus WCA, (omega dt)^2 ~ 0.03).
    CHECK(coarse < 0.05);
    CHECK(coarse / fine > 3.0 && coarse / fine < 5.5);
}

MNEMO_TEST(nve_run_is_time_reversible) {
    Melt system = melt(6);
    const core::State start = system.state;
    exec::Executor executor(1);
    forces::ForceField field(system.topology, field_params(), simd::Isa::kScalar);
    md::Integrator forward(field, integrator_params(md::Thermostat::kNone, 0.002), 1);
    (void)forward.prime(system.state, system.motif_state, executor);
    for (int step = 0; step < 100; ++step) {
        (void)forward.step(system.state, system.motif_state, executor);
    }
    for (std::size_t i = 0; i < system.state.size(); ++i) {
        system.state.vx[i] = -system.state.vx[i];
        system.state.vy[i] = -system.state.vy[i];
        system.state.vz[i] = -system.state.vz[i];
    }
    for (int step = 0; step < 100; ++step) {
        (void)forward.step(system.state, system.motif_state, executor);
    }
    double worst = 0.0;
    for (std::size_t i = 0; i < start.size(); ++i) {
        worst = test::worst_of(worst, std::abs(system.state.x[i] - start.x[i]));
        worst = test::worst_of(worst, std::abs(system.state.y[i] - start.y[i]));
        worst = test::worst_of(worst, std::abs(system.state.z[i] - start.z[i]));
    }
    test::note(std::format("largest position error after 100 steps forward and back: {:.2e}", worst));
    CHECK(worst < 1e-9);
}

MNEMO_TEST(dpd_run_conserves_momentum) {
    Melt system = melt(7);
    double worst = 0.0;
    run(system, integrator_params(md::Thermostat::kDpd, 0.005), 300, 1,
        [&](const core::State& state, const forces::EnergyTerms&, const md::Integrator&) {
            for (const double p : md::total_momentum(state, 1.0)) {
                worst = test::worst_of(worst, std::abs(p));
            }
        });
    test::note(std::format("largest |P| component over 300 steps: {:.2e}", worst));
    CHECK(worst < 1e-10);
}

// BAOAB's full-step kinetic temperature runs about 1 % low at dt 0.005 here (an O(dt^2) effect of the
// stiff bond modes); the tolerance covers that and the run-to-run scatter of the four-run mean.
MNEMO_TEST(dpd_run_holds_the_set_temperature) {
    const double temperature = mean_temperature(md::Thermostat::kDpd);
    test::note(std::format("mean kinetic temperature of 4 runs, steps 1001-3000: {:.4f}", temperature));
    CHECK(std::abs(temperature - 1.0) < 0.025);
}

MNEMO_TEST(langevin_run_holds_the_set_temperature) {
    const double temperature = mean_temperature(md::Thermostat::kLangevin);
    test::note(std::format("mean kinetic temperature of 4 runs, steps 1001-3000: {:.4f}", temperature));
    CHECK(std::abs(temperature - 1.0) < 0.025);
}

MNEMO_TEST(thermostatted_run_keeps_its_conserved_energy) {
    Melt system = melt(10);
    double first = 0.0;
    double worst = 0.0;
    bool have_first = false;
    run(system, integrator_params(md::Thermostat::kDpd, 0.002), 500, 1,
        [&](const core::State& state, const forces::EnergyTerms& energy, const md::Integrator& integrator) {
            const double conserved = md::kinetic_energy(state, 1.0) + energy.total() + integrator.bath_energy();
            if (!have_first) {
                first = conserved;
                have_first = true;
            }
            worst = test::worst_of(worst, std::abs(conserved - first));
        });
    test::note(std::format("max |conserved - first| per bead over 500 steps: {:.3e}",
                           worst / static_cast<double>(system.state.size())));
    // The splitting error is of the size seen without a thermostat at this dt (~3e-3 per bead). The
    // thermostat meanwhile removes the ~1.7 per bead that the relaxing lattice start releases, so a wrong
    // sign or a missed term in the bath bookkeeping would move the sum by order one per bead.
    CHECK(worst / static_cast<double>(system.state.size()) < 5e-3);
}

MNEMO_TEST(trajectory_does_not_depend_on_thread_count) {
    Melt one = melt(11);
    Melt four = melt(11);
    const md::IntegratorParams params = integrator_params(md::Thermostat::kDpd, 0.005);
    const auto ignore = [](const core::State&, const forces::EnergyTerms&, const md::Integrator&) {};
    run(one, params, 200, 1, ignore);
    run(four, params, 200, 4, ignore);
    CHECK(one.state.x == four.state.x);
    CHECK(one.state.y == four.state.y);
    CHECK(one.state.z == four.state.z);
    CHECK(one.state.vx == four.state.vx);
    CHECK(one.state.vz == four.state.vz);
}

MNEMO_TEST(integrator_needs_prime_and_a_covering_list) {
    Melt system = melt(12);
    exec::Executor executor(1);
    forces::ForceField field(system.topology, field_params(), simd::Isa::kScalar);
    md::Integrator integrator(field, integrator_params(md::Thermostat::kNone, 0.005), 1);
    CHECK_THROWS((void)integrator.step(system.state, system.motif_state, executor), std::logic_error);
    md::IntegratorParams wide = integrator_params(md::Thermostat::kDpd, 0.005);
    wide.dpd_cutoff = 1.5;  // beyond the WCA-range list of `field`
    CHECK_THROWS((void)md::Integrator(field, wide, 1), std::invalid_argument);
}

MNEMO_TEST(slab_centre_follows_the_period) {
    // Beads around z = 0 on a period of 30: the centre plane is their mean through the wrap, not 15.
    core::State state;
    state.box = core::Box::orthorhombic(10.0, 10.0, 30.0);
    state.resize(4);
    const std::array<double, 4> z{29.0, 29.5, 0.5, 1.5};  // offsets -1, -0.5, 0.5, 1.5 from 0
    for (std::size_t i = 0; i < 4; ++i) {
        state.z[i] = z[i] + 60.0;  // unwrapped positions two periods up
    }
    const double centre = md::slab_centre_z(state);
    const double offset = centre - 30.0 * std::nearbyint(centre / 30.0);
    test::note(std::format("centre {:.6f} (expected 0.125 on the period)", offset));
    CHECK(std::abs(offset - 0.125) < 1e-9);
}

MNEMO_TEST(zone_langevin_touches_only_its_zone_and_relaxes_it_to_kt) {
    // Beads at |z - centre| = 1 (core) and 9 (surface) of a slab of half-thickness 10, zone depth 4: the core zone's
    // O step moves only the core beads' velocities, the surface zone's only the others, and each relaxes them to
    // kT / m. Zone friction 0 is no step at all.
    core::State state;
    state.box = core::Box::orthorhombic(10.0, 10.0, 40.0);
    state.resize(4);
    const std::array<double, 4> z{19.0, 21.0, 11.0, 29.0};  // centre plane 20: two core beads, two surface beads
    for (std::size_t i = 0; i < 4; ++i) {
        state.z[i] = z[i];
    }
    md::IntegratorParams params = integrator_params(md::Thermostat::kDpd, 0.05);
    params.kt = 1.7;
    params.mass = 2.0;
    params.zone_half = 10.0;
    params.zone_depth = 4.0;
    CHECK(md::zone_langevin_step(state, params, 4, 0) == 0.0);  // zone_gamma 0
    CHECK(state.vx[0] == 0.0 && state.vx[2] == 0.0);
    params.zone_gamma = 1.0;
    for (const bool surface : {false, true}) {
        params.zone_surface = surface;
        for (std::size_t i = 0; i < 4; ++i) {
            state.vx[i] = state.vy[i] = state.vz[i] = 0.0;
        }
        std::array<double, 4> sum2{};
        std::size_t samples = 0;
        for (std::uint64_t step = 0; step < 40000; ++step) {
            (void)md::zone_langevin_step(state, params, 4, step);
            if (step >= 200) {
                for (std::size_t i = 0; i < 4; ++i) {
                    sum2[i] += state.vx[i] * state.vx[i] + state.vy[i] * state.vy[i] + state.vz[i] * state.vz[i];
                }
                samples += 3;
            }
        }
        const std::size_t moved = surface ? 2 : 0;  // first bead of the zone
        const std::size_t still = surface ? 0 : 2;
        const double variance = (sum2[moved] + sum2[moved + 1]) / static_cast<double>(2 * samples);
        test::note(std::format("{} zone: <v^2> = {:.4f} (kT / m = 0.85), other zone {:.1e}", surface ? "surface" : "core",
                               variance, sum2[still] + sum2[still + 1]));
        CHECK(std::abs(variance / 0.85 - 1.0) < 0.03);
        CHECK(sum2[still] == 0.0 && sum2[still + 1] == 0.0);
    }
}

MNEMO_TEST(zone_langevin_sphere_takes_the_distance_from_the_centre_of_mass) {
    // A droplet of radius 10 with its centre at (38, 2, 20) in a cubic box of 40, so that it lies across two
    // faces; zone depth 4: the core zone is the beads closer than 6 to the centre. Beads 0, 1 (distance 1) and
    // 4, 5 (5.196) are core beads; beads 2, 3 (7.071, but only 5 from the centre plane normal to z) are
    // surface beads of the sphere and core beads of a slab.
    core::State state;
    state.box = core::Box::orthorhombic(40.0, 40.0, 40.0);
    state.resize(6);
    const std::array<std::array<double, 3>, 6> r{{{37.0, 2.0, 20.0}, {39.0, 2.0, 20.0}, {38.0, 7.0, 25.0},
                                                  {38.0, 37.0, 15.0}, {1.0, 5.0, 23.0}, {35.0, 39.0, 17.0}}};
    for (std::size_t i = 0; i < 6; ++i) {
        state.x[i] = r[i][0];
        state.y[i] = r[i][1];
        state.z[i] = r[i][2];
    }
    md::IntegratorParams params = integrator_params(md::Thermostat::kDpd, 0.05);
    params.kt = 1.7;
    params.mass = 2.0;
    params.zone_half = 10.0;
    params.zone_depth = 4.0;
    params.zone_sphere = true;
    CHECK(md::zone_langevin_step(state, params, 4, 0) == 0.0);  // zone_gamma 0
    CHECK(state.vx[0] == 0.0 && state.vx[2] == 0.0);
    params.zone_gamma = 1.0;
    const std::array<bool, 6> core{true, true, false, false, true, true};
    for (const bool surface : {false, true}) {
        params.zone_surface = surface;
        for (std::size_t i = 0; i < 6; ++i) {
            state.vx[i] = state.vy[i] = state.vz[i] = 0.0;
        }
        std::array<double, 6> sum2{};
        std::size_t samples = 0;
        double worst_energy = 0.0;
        for (std::uint64_t step = 0; step < 40000; ++step) {
            double before = 0.0;
            double after = 0.0;
            for (std::size_t i = 0; i < 6; ++i) {
                before += state.vx[i] * state.vx[i] + state.vy[i] * state.vy[i] + state.vz[i] * state.vz[i];
            }
            const double change = md::zone_langevin_step(state, params, 4, step);
            for (std::size_t i = 0; i < 6; ++i) {
                after += state.vx[i] * state.vx[i] + state.vy[i] * state.vy[i] + state.vz[i] * state.vz[i];
            }
            worst_energy = test::worst_of(worst_energy, std::abs(change - 0.5 * params.mass * (after - before)));
            if (step >= 200) {
                for (std::size_t i = 0; i < 6; ++i) {
                    sum2[i] += state.vx[i] * state.vx[i] + state.vy[i] * state.vy[i] + state.vz[i] * state.vz[i];
                }
                samples += 3;
            }
        }
        double moved = 0.0;
        double still = 0.0;
        std::size_t in_zone = 0;
        for (std::size_t i = 0; i < 6; ++i) {
            if (core[i] != surface) {
                moved += sum2[i];
                ++in_zone;
            } else {
                still += sum2[i];
            }
        }
        const double variance = moved / static_cast<double>(in_zone * samples);
        test::note(std::format("sphere, {} zone: {} beads, <v^2> = {:.4f} (kT / m = 0.85), other zone {:.1e}, energy "
                               "bookkeeping off by {:.1e}",
                               surface ? "surface" : "core", in_zone, variance, still, worst_energy));
        CHECK(in_zone == (surface ? 2U : 4U));
        CHECK(std::abs(variance / 0.85 - 1.0) < 0.03);
        CHECK(still == 0.0);
        CHECK(worst_energy < 1e-12);
    }
    // The slab's zone of the same numbers takes beads 2 and 3 into its core.
    params.zone_sphere = false;
    params.zone_surface = false;
    for (std::size_t i = 0; i < 6; ++i) {
        state.vx[i] = state.vy[i] = state.vz[i] = 0.0;
    }
    (void)md::zone_langevin_step(state, params, 4, 7);
    CHECK(state.vx[2] != 0.0 && state.vx[3] != 0.0 && state.vx[0] != 0.0);

    // Beads on one line along z through the centre are as far from the centre as from the centre plane: the
    // two shapes then take the same beads, and draw the same numbers for them, bit for bit.
    core::State line;
    line.box = core::Box::orthorhombic(40.0, 40.0, 40.0);
    line.resize(4);
    const std::array<double, 4> z{19.0, 21.0, 11.0, 29.0};
    core::State other;
    for (std::size_t i = 0; i < 4; ++i) {
        line.x[i] = 12.5;
        line.y[i] = 30.25;
        line.z[i] = z[i];
        line.vx[i] = 0.1 * static_cast<double>(i);
    }
    other = line;
    const std::array<double, 4> start{line.vx[0], line.vx[1], line.vx[2], line.vx[3]};
    for (const bool surface : {false, true}) {
        params.zone_surface = surface;
        for (std::uint64_t step = 0; step < 50; ++step) {
            params.zone_sphere = false;
            const double slab_change = md::zone_langevin_step(line, params, 9, step);
            params.zone_sphere = true;
            const double sphere_change = md::zone_langevin_step(other, params, 9, step);
            CHECK(slab_change == sphere_change);
        }
        CHECK(line.vx == other.vx && line.vy == other.vy && line.vz == other.vz);
        // The core zone (first) moves beads 0 and 1 and leaves 2 and 3; the surface zone then moves those.
        CHECK(line.vx[0] != start[0] && line.vx[1] != start[1]);
        CHECK(surface ? (line.vx[2] != start[2] && line.vx[3] != start[3])
                      : (line.vx[2] == start[2] && line.vx[3] == start[3]));
    }
}

}  // namespace mnemo

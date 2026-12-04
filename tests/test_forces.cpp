#include <algorithm>
#include <cmath>
#include <cstdint>
#include <format>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/state.hpp"
#include "exec/executor.hpp"
#include "forces/force_field.hpp"
#include "model/lattice_init.hpp"
#include "model/topology.hpp"
#include "simd/isa.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"

namespace mnemo {
namespace {

struct System {
    model::Topology topology;
    core::State state;
    std::vector<std::uint8_t> motif_state;
};

// Three 16-bead chains with two motifs each, as random walks packed in a sphere in a large box;
// motif states alternate D, O, D, O, ...
System cluster(std::uint64_t seed) {
    System system{model::make_uniform_topology(3, {16, 2, 4}), {}, {}};
    system.state = test::random_walk_state(system.topology, 40.0, 3.2, seed);
    system.motif_state.resize(system.topology.motif_count());
    for (std::size_t m = 0; m < system.motif_state.size(); ++m) {
        system.motif_state[m] = static_cast<std::uint8_t>(m % 2);
    }
    return system;
}

// 16 chains of 32 beads on a jittered lattice at density 0.85, large enough for a cell list.
System dense(double jitter) {
    System system{model::make_uniform_topology(16, {32, 4, 4}), {}, {}};
    system.state = model::make_lattice_state(system.topology, 0.85, jitter, 3);
    system.motif_state.assign(system.topology.motif_count(), 1);
    return system;
}

forces::ForceFieldParams all_terms() {
    forces::ForceFieldParams params;
    params.bend = {.kappa_spacer = 0.7, .kappa_d = 1.9, .kappa_o = 5.3, .delta = 0.1};
    return params;
}

forces::ForceFieldParams only_wca() {
    forces::ForceFieldParams params = all_terms();
    params.fene.k = 0.0;
    params.bend = {.kappa_spacer = 0.0, .kappa_d = 0.0, .kappa_o = 0.0, .delta = 0.1};
    return params;
}

forces::ForceFieldParams only_fene() {
    forces::ForceFieldParams params = all_terms();
    params.wca.epsilon = 0.0;
    params.bend = {.kappa_spacer = 0.0, .kappa_d = 0.0, .kappa_o = 0.0, .delta = 0.1};
    return params;
}

forces::ForceFieldParams only_bend(double delta) {
    forces::ForceFieldParams params = all_terms();
    params.wca.epsilon = 0.0;
    params.fene.k = 0.0;
    params.bend.delta = delta;
    return params;
}

// params with the attraction on: lambda 0.6 out to `cutoff`.
forces::ForceFieldParams attractive(forces::ForceFieldParams params, double cutoff) {
    params.attraction = {.lambda = 0.6, .cutoff = cutoff};
    return params;
}

forces::EnergyTerms evaluate(const System& system, const forces::ForceFieldParams& params, simd::Isa isa,
                             core::State& state, std::size_t threads = 1) {
    exec::Executor executor(threads);
    forces::ForceField field(system.topology, params, isa);
    return field.compute(state, system.motif_state, executor);
}

// Compares every force component with a central difference of the total energy.
void check_finite_differences(const System& system, const forces::ForceFieldParams& params) {
    exec::Executor executor(1);
    forces::ForceField field(system.topology, params, simd::Isa::kScalar);
    core::State analytic = system.state;
    (void)field.compute(analytic, system.motif_state, executor);
    constexpr double h = 1e-5;
    double worst = 0.0;
    double largest = 0.0;
    for (std::size_t bead = 0; bead < system.state.size(); ++bead) {
        for (int axis = 0; axis < 3; ++axis) {
            core::State probe = system.state;
            test::coordinate(probe, bead, axis) += h;
            const double up = field.compute(probe, system.motif_state, executor).total();
            test::coordinate(probe, bead, axis) -= 2.0 * h;
            const double down = field.compute(probe, system.motif_state, executor).total();
            const double numeric = -(up - down) / (2.0 * h);
            const double exact = test::force(analytic, bead, axis);
            worst = test::worst_of(worst, std::abs(numeric - exact) / (1.0 + std::abs(exact)));
            largest = test::worst_of(largest, std::abs(exact));
        }
    }
    test::note(std::format("largest |F| {:.3g}, worst |dF| / (1 + |F|) {:.2e}", largest, worst));
    CHECK(largest > 0.0);
    CHECK(worst < 1e-6);
}

}  // namespace

MNEMO_TEST(wca_forces_match_finite_differences) { check_finite_differences(cluster(1), only_wca()); }

MNEMO_TEST(fene_forces_match_finite_differences) { check_finite_differences(cluster(2), only_fene()); }

MNEMO_TEST(bend_forces_match_finite_differences) { check_finite_differences(cluster(3), only_bend(0.1)); }

MNEMO_TEST(bend_forces_without_regularisation_match_finite_differences) {
    check_finite_differences(cluster(4), only_bend(0.0));
}

MNEMO_TEST(all_forces_match_finite_differences) {
    check_finite_differences(cluster(5), all_terms());
    check_finite_differences(dense(0.1), all_terms());
}

MNEMO_TEST(attraction_forces_match_finite_differences) {
    // The force jumps by lambda F_LJ(r_c) at the cutoff, so each system gets a cutoff near 2.5 that no pair comes
    // within 1e-4 of, ten times the step of check_finite_differences.
    const System loose = cluster(11);
    const System packed = dense(0.1);
    const test::ClearCutoff loose_cutoff = test::cutoff_clear_of_pairs(loose.state, 2.4, 2.6);
    const test::ClearCutoff packed_cutoff = test::cutoff_clear_of_pairs(packed.state, 2.4, 2.6);
    test::note(std::format("cutoffs {:.6f} and {:.6f}, {:.1e} and {:.1e} from the nearest pair", loose_cutoff.cutoff,
                           packed_cutoff.cutoff, loose_cutoff.gap, packed_cutoff.gap));
    CHECK(loose_cutoff.gap > 1e-4);
    CHECK(packed_cutoff.gap > 1e-4);
    check_finite_differences(loose, attractive(only_wca(), loose_cutoff.cutoff));
    check_finite_differences(packed, attractive(all_terms(), packed_cutoff.cutoff));
}

MNEMO_TEST(forces_carry_no_net_force_or_torque) {
    const System system = cluster(6);
    core::State state = system.state;
    (void)evaluate(system, all_terms(), simd::Isa::kScalar, state);
    double net[3] = {0.0, 0.0, 0.0};
    double torque[3] = {0.0, 0.0, 0.0};
    double scale = 0.0;
    for (std::size_t i = 0; i < state.size(); ++i) {
        net[0] += state.fx[i];
        net[1] += state.fy[i];
        net[2] += state.fz[i];
        torque[0] += state.y[i] * state.fz[i] - state.z[i] * state.fy[i];
        torque[1] += state.z[i] * state.fx[i] - state.x[i] * state.fz[i];
        torque[2] += state.x[i] * state.fy[i] - state.y[i] * state.fx[i];
        const double r = std::sqrt(state.x[i] * state.x[i] + state.y[i] * state.y[i] + state.z[i] * state.z[i]);
        const double f =
            std::sqrt(state.fx[i] * state.fx[i] + state.fy[i] * state.fy[i] + state.fz[i] * state.fz[i]);
        scale += r * f;
    }
    for (int axis = 0; axis < 3; ++axis) {
        CHECK(std::abs(net[axis]) <= 1e-12 * scale);
        CHECK(std::abs(torque[axis]) <= 1e-12 * scale);
    }
}

MNEMO_TEST(simd_kernels_match_scalar) {
    const simd::CpuFeatures features = simd::detect_cpu_features();
    for (const forces::ForceFieldParams& params : {all_terms(), attractive(all_terms(), 2.5)}) {
        const char* pair = forces::has_attraction(params) ? "WCA + attraction" : "WCA";
        for (const System& system : {cluster(7), dense(0.15)}) {
            core::State reference = system.state;
            const double reference_energy = evaluate(system, params, simd::Isa::kScalar, reference).total();
            double force_scale = 0.0;
            for (std::size_t i = 0; i < reference.size(); ++i) {
                force_scale = test::worst_of(force_scale, std::abs(reference.fx[i]));
                force_scale = test::worst_of(force_scale, std::abs(reference.fy[i]));
                force_scale = test::worst_of(force_scale, std::abs(reference.fz[i]));
            }
            for (const simd::Isa isa : {simd::Isa::kAvx, simd::Isa::kAvx2, simd::Isa::kAvx512}) {
                if (!simd::supports(features, isa)) {
                    test::note(std::format("{} skipped: this CPU lacks it", simd::isa_name(isa)));
                    continue;
                }
                core::State state = system.state;
                const double energy = evaluate(system, params, isa, state).total();
                double worst = 0.0;
                for (std::size_t i = 0; i < state.size(); ++i) {
                    worst = test::worst_of(worst, std::abs(state.fx[i] - reference.fx[i]));
                    worst = test::worst_of(worst, std::abs(state.fy[i] - reference.fy[i]));
                    worst = test::worst_of(worst, std::abs(state.fz[i] - reference.fz[i]));
                }
                test::note(std::format("{}, {} on {} beads: max|dF|/max|F| {:.2e}, |dE|/|E| {:.2e}", pair,
                                       simd::isa_name(isa), state.size(), worst / force_scale,
                                       std::abs(energy - reference_energy) / std::abs(reference_energy)));
                CHECK(worst <= 1e-12 * force_scale);
                CHECK(std::abs(energy - reference_energy) <= 1e-12 * std::abs(reference_energy));
            }
        }
    }
}

MNEMO_TEST(results_do_not_depend_on_thread_count) {
    const System system = dense(0.15);
    const simd::Isa isa = simd::best_isa(simd::detect_cpu_features());
    for (const forces::ForceFieldParams& params : {all_terms(), attractive(all_terms(), 2.5)}) {
        core::State one = system.state;
        core::State four = system.state;
        const forces::EnergyTerms e1 = evaluate(system, params, isa, one, 1);
        const forces::EnergyTerms e4 = evaluate(system, params, isa, four, 4);
        CHECK(one.fx == four.fx);
        CHECK(one.fy == four.fy);
        CHECK(one.fz == four.fz);
        CHECK(e1.wca == e4.wca);
        CHECK(e1.fene == e4.fene);
        CHECK(e1.bend == e4.bend);
    }
}

MNEMO_TEST(single_pair_and_bond_follow_their_formulas) {
    // Two straight 3-bead chains 1.3 apart along x (beyond the WCA cutoff), side by side 1.0 apart in y:
    // the only WCA pair is bead 0 with bead 3, at r = sigma.
    System system{model::make_uniform_topology(2, {3, 0, 2}), {}, {}};
    system.state.box = core::Box::cubic(30.0);
    system.state.resize(6);
    for (std::size_t bead = 0; bead < 3; ++bead) {
        system.state.x[bead] = 10.0 + 1.3 * static_cast<double>(bead);
        system.state.y[bead] = 10.0;
        system.state.x[bead + 3] = 10.0 - 1.3 * static_cast<double>(bead);
        system.state.y[bead + 3] = 11.0;
    }
    for (std::size_t bead = 0; bead < 6; ++bead) {
        system.state.z[bead] = 10.0;
    }
    forces::ForceFieldParams params = only_wca();
    core::State state = system.state;
    const forces::EnergyTerms wca = evaluate(system, params, simd::Isa::kScalar, state);
    CHECK_NEAR(wca.wca, 1.0, 1e-14);  // 4 (1 - 1) + 1
    CHECK_NEAR(state.fy[0], -24.0, 1e-12);
    CHECK_NEAR(state.fy[3], 24.0, 1e-12);
    CHECK_NEAR(state.fx[1], 0.0, 1e-14);

    params = only_fene();
    state = system.state;
    const forces::EnergyTerms fene = evaluate(system, params, simd::Isa::kScalar, state);
    const double one_bond = -0.5 * 30.0 * 1.5 * 1.5 * std::log(1.0 - 1.3 * 1.3 / (1.5 * 1.5));
    CHECK_NEAR(fene.fene, 4.0 * one_bond, 1e-11);
    CHECK_NEAR(state.fx[0], 30.0 * 1.3 / (1.0 - 1.3 * 1.3 / 2.25), 1e-11);
}

MNEMO_TEST(attraction_pair_follows_its_formula) {
    // Two 3-bead chains with their beads 3 apart along x and FENE off (R0 = 10 allows the long bonds): bead 0 and
    // bead 3, r apart along y, are the only pair within r_c = 2.5. Inside the WCA core the pair is
    // U_LJ + epsilon - lambda (epsilon + U_LJ(r_c)) with the full LJ force, beyond it lambda (U_LJ - U_LJ(r_c))
    // with lambda times the force, and nothing beyond r_c.
    System system{model::make_uniform_topology(2, {3, 0, 2}), {}, {}};
    system.state.box = core::Box::cubic(40.0);
    system.state.resize(6);
    const auto lj = [](double r) {
        const double s6 = 1.0 / (r * r * r * r * r * r);
        return 4.0 * (s6 * s6 - s6);
    };
    const auto lj_force = [](double r) {
        const double s6 = 1.0 / (r * r * r * r * r * r);
        return 24.0 * (2.0 * s6 * s6 - s6) / r;
    };
    const double core = std::pow(2.0, 1.0 / 6.0);
    const double below_core = core * (1.0 - 1e-9);
    const double above_core = core * (1.0 + 1e-9);
    const double below_cutoff = 2.5 * (1.0 - 1e-9);
    for (const simd::Isa isa : simd::supported_isas(simd::detect_cpu_features())) {
        for (const double lambda : {0.6, 1.0}) {
            forces::ForceFieldParams params = only_wca();
            params.fene.r0 = 10.0;
            params.attraction = {.lambda = lambda, .cutoff = 2.5};
            const auto pair_at = [&](double r, core::State& state) {
                state = system.state;
                for (std::size_t bead = 0; bead < 3; ++bead) {
                    state.x[bead] = 10.0 + 3.0 * static_cast<double>(bead);
                    state.y[bead] = 10.0;
                    state.x[bead + 3] = 10.0 - 3.0 * static_cast<double>(bead);
                    state.y[bead + 3] = 10.0 + r;
                }
                for (std::size_t bead = 0; bead < 6; ++bead) {
                    state.z[bead] = 10.0;
                }
                return evaluate(system, params, isa, state).wca;
            };
            double worst = 0.0;
            for (const double r : {1.0, 1.05, 1.5, 2.4, 2.6, below_core, above_core, below_cutoff}) {
                core::State state;
                const double energy = pair_at(r, state);
                const double d = state.y[3] - state.y[0];  // r as the engine sees it, after rounding 10 + r
                const double expected = d >= 2.5   ? 0.0
                                        : d < core ? lj(d) + 1.0 - lambda * (1.0 + lj(2.5))
                                                   : lambda * (lj(d) - lj(2.5));
                const double force = d >= 2.5 ? 0.0 : d < core ? lj_force(d) : lambda * lj_force(d);
                worst = test::worst_of(worst, std::abs(energy - expected));
                worst = test::worst_of(worst, std::abs(state.fy[0] + force));
                worst = test::worst_of(worst, std::abs(state.fy[3] - force));
                worst = test::worst_of(worst, std::abs(state.fx[1]));
            }
            // The energy is continuous at the core, where the LJ force is zero, and at r_c, where it jumps.
            core::State state;
            const double inside = pair_at(below_core, state);
            const double outside = pair_at(above_core, state);
            const double at_cutoff = pair_at(below_cutoff, state);
            test::note(std::format("{}, lambda {}: worst |difference| {:.1e}; U at the core {:.15f} | {:.15f}, "
                                   "just inside r_c {:.1e}",
                                   simd::isa_name(isa), lambda, worst, inside, outside, at_cutoff));
            CHECK(worst < 1e-12);
            CHECK(std::abs(inside - outside) < 1e-12);
            CHECK_NEAR(inside, -lambda * (1.0 + lj(2.5)), 1e-12);
            CHECK(std::abs(at_cutoff) < 1e-9);
        }
    }
}

MNEMO_TEST(bend_constant_follows_motif_state) {
    System system = cluster(8);
    forces::ForceFieldParams params = only_bend(0.1);
    params.bend.kappa_spacer = 0.0;
    params.bend.kappa_d = 0.0;
    params.bend.kappa_o = 1.0;
    core::State state = system.state;
    system.motif_state.assign(system.topology.motif_count(), 0);
    CHECK(evaluate(system, params, simd::Isa::kScalar, state).bend == 0.0);
    system.motif_state.assign(system.topology.motif_count(), 1);
    const double all_o = evaluate(system, params, simd::Isa::kScalar, state).bend;
    CHECK(all_o > 0.0);
    params.bend.kappa_d = 1.0;
    system.motif_state.assign(system.topology.motif_count(), 0);
    CHECK_NEAR(evaluate(system, params, simd::Isa::kScalar, state).bend, all_o, 1e-13);
}

MNEMO_TEST(overstretched_fene_bond_is_an_error) {
    System system = cluster(9);
    // Pull bead 1 away from bead 0 to 1.6 sigma, beyond R0 = 1.5.
    const double dx = system.state.x[1] - system.state.x[0];
    const double dy = system.state.y[1] - system.state.y[0];
    const double dz = system.state.z[1] - system.state.z[0];
    const double scale = 1.6 / std::sqrt(dx * dx + dy * dy + dz * dz);
    system.state.x[1] = system.state.x[0] + scale * dx;
    system.state.y[1] = system.state.y[0] + scale * dy;
    system.state.z[1] = system.state.z[0] + scale * dz;
    core::State state = system.state;
    std::string message;
    try {
        (void)evaluate(system, all_terms(), simd::Isa::kScalar, state);
    } catch (const std::domain_error& error) {
        message = error.what();
    }
    // The error must be the FENE one, not some other domain error such as a non-finite force.
    CHECK(message.starts_with("FENE bond 0-1 is 1.6 long"));
}

MNEMO_TEST(worst_of_keeps_a_nan) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    CHECK(test::worst_of(1.0, 2.0) == 2.0);
    CHECK(std::isnan(test::worst_of(1.0, nan)));
    CHECK(std::isnan(test::worst_of(test::worst_of(0.0, nan), 5.0)));
    CHECK(!(test::worst_of(0.0, nan) < 1e-6));  // what a tolerance check after a NaN sees
}

// A 3-bead chain whose first two beads coincide (the review's probe): the WCA pair is singular, the
// bonds and the regularised bend are not.
static System overlapping_trimer() {
    System system{model::make_uniform_topology(1, {3, 0, 2}), {}, {}};
    system.state.box = core::Box::cubic(10.0);
    system.state.resize(3);
    system.state.x = {2.0, 2.0, 3.0};
    system.state.y = {5.0, 5.0, 5.0};
    system.state.z = {5.0, 5.0, 5.0};
    return system;
}

MNEMO_TEST(overlapping_beads_are_an_error) {
    for (const simd::Isa isa : simd::supported_isas(simd::detect_cpu_features())) {
        const System system = overlapping_trimer();
        core::State state = system.state;
        std::string message;
        try {
            (void)evaluate(system, all_terms(), isa, state);
        } catch (const std::domain_error& error) {
            message = error.what();
        }
        test::note(std::format("{}: {}", simd::isa_name(isa), message));
        CHECK(message.find("non-finite force on bead 0") != std::string::npos);
        CHECK(message.find("is 0 sigma away") != std::string::npos);
    }
}

MNEMO_TEST(zero_epsilon_skips_the_singular_wca_pair) {
    const System system = overlapping_trimer();
    forces::ForceFieldParams params = all_terms();
    params.wca.epsilon = 0.0;
    core::State state = system.state;
    const forces::EnergyTerms energy = evaluate(system, params, simd::Isa::kScalar, state);
    CHECK(energy.wca == 0.0);
    CHECK(std::isfinite(energy.total()));
    for (std::size_t i = 0; i < state.size(); ++i) {
        CHECK(std::isfinite(state.fx[i]) && std::isfinite(state.fy[i]) && std::isfinite(state.fz[i]));
    }
}

MNEMO_TEST(force_field_rejects_mismatched_inputs) {
    const System system = cluster(10);
    exec::Executor executor(1);
    forces::ForceField field(system.topology, all_terms(), simd::Isa::kScalar);
    core::State state = system.state;
    const std::vector<std::uint8_t> too_few(system.topology.motif_count() - 1, 0);
    CHECK_THROWS((void)field.compute(state, too_few, executor), std::invalid_argument);
    forces::ForceFieldParams bad = all_terms();
    bad.fene.r0 = -1.0;
    CHECK_THROWS((void)forces::ForceField(system.topology, bad, simd::Isa::kScalar), std::invalid_argument);
}

}  // namespace mnemo

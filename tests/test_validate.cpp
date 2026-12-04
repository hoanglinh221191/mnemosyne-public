#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "analysis/run_reader.hpp"
#include "app/commands.hpp"
#include "cli/options.hpp"
#include "core/state.hpp"
#include "exec/executor.hpp"
#include "forces/force_field.hpp"
#include "model/topology.hpp"
#include "rng/pcg32.hpp"
#include "simd/isa.hpp"
#include "stickers/graph.hpp"
#include "stickers/model.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"
#include "validate/cases.hpp"
#include "validate/ladder_reference.hpp"
#include "validate/pair_reference.hpp"
#include "validate/reference_energy.hpp"
#include "validate/run_observables.hpp"
#include "validate/sampler.hpp"
#include "validate/statistics.hpp"

namespace mnemo {
namespace {

using validate::Vec;

// The reference model of one chain type, with every parameter away from its default.
validate::ReferenceModel tuned_model(const model::ChainSpec& spec) {
    validate::ReferenceModel model;
    model.backbone.bend = {.kappa_spacer = 0.7, .kappa_d = 1.5, .kappa_o = 6.0, .delta = 0.1};
    model.stickers.a0 = 0.3;
    model.stickers.eps_dd = 2.1;
    model.stickers.eps_do = 2.7;
    model.stickers.eps_oo = 4.4;
    model.stickers.eps3 = 1.2;
    model.stickers.kappa_s = 2.5;
    model.stickers.g_bind = 0.4;
    model.stickers.dg0 = 1.1;
    model.shape = validate::molecule_shape(spec);
    return model;
}

// Mean of samples and its standard error from `batches` consecutive batches.
std::pair<double, double> batch_mean(const std::vector<double>& samples, std::size_t batches) {
    std::vector<double> means(batches, 0.0);
    const std::size_t per = samples.size() / batches;
    for (std::size_t b = 0; b < batches; ++b) {
        for (std::size_t i = 0; i < per; ++i) {
            means[b] += samples[b * per + i] / static_cast<double>(per);
        }
    }
    double mean = 0.0;
    for (const double m : means) {
        mean += m / static_cast<double>(batches);
    }
    double variance = 0.0;
    for (const double m : means) {
        variance += (m - mean) * (m - mean) / static_cast<double>(batches - 1);
    }
    return {mean, std::sqrt(variance / static_cast<double>(batches))};
}

}  // namespace

MNEMO_TEST(reference_energy_matches_the_engine) {
    // Three molecules of 7 beads (a motif of 5 between two spacers) side by side, jostled, linked 0-1-2, with
    // every combination of motif states: the reference Hamiltonian, written apart from the force field and
    // the sticker terms, must give their energies, with the attraction off and on.
    const model::ChainSpec spec{7, 1, 5};
    const model::Topology topology = model::make_uniform_topology(3, spec);
    core::State state;
    state.box = core::Box::cubic(12.0);
    state.resize(topology.bead_count());
    rng::Pcg32 random(7, 1);
    for (std::size_t chain = 0; chain < 3; ++chain) {
        for (std::size_t i = 0; i < 7; ++i) {
            const std::size_t bead = 7 * chain + i;
            state.x[bead] = 0.97 * static_cast<double>(i) + 0.06 * (random.next_unit() - 0.5);
            state.y[bead] = 1.02 * static_cast<double>(chain) + 0.06 * (random.next_unit() - 0.5);
            state.z[bead] = 0.06 * (random.next_unit() - 0.5);
        }
    }
    const auto molecule = [&](std::size_t chain) {
        std::vector<Vec> x(7);
        for (std::size_t i = 0; i < 7; ++i) {
            const std::size_t bead = 7 * chain + i;
            x[i] = {state.x[bead], state.y[bead], state.z[bead]};
        }
        return x;
    };
    const std::array<std::vector<Vec>, 3> x{molecule(0), molecule(1), molecule(2)};
    std::vector<double> pair_energy;  // the engine's WCA term without and with the attraction
    for (const double lambda : {0.0, 0.6}) {
        validate::ReferenceModel ref = tuned_model(spec);
        ref.backbone.attraction = {.lambda = lambda, .cutoff = 2.5};
        forces::ForceFieldParams backbone = ref.backbone;
        forces::ForceField field(topology, backbone, simd::Isa::kScalar);
        stickers::StickerModel sticker_model(topology, ref.stickers, backbone.bend);
        exec::Executor executor(1);
        double worst = 0.0;
        double worst_backbone = 0.0;
        for (std::uint8_t states = 0; states < 8; ++states) {
            stickers::StickerState sticker_state = stickers::make_sticker_state(3);
            for (std::uint32_t m = 0; m < 3; ++m) {
                sticker_state.z[m] = (states >> m) & 1U;
            }
            sticker_state.graph.link(0, 1);
            sticker_state.graph.link(1, 2);
            const forces::EnergyTerms engine = field.compute(state, sticker_state.z, executor);
            const double engine_stickers = sticker_model.energy(state, sticker_state).total();
            if (states == 0) {
                pair_energy.push_back(engine.wca);
            }

            double backbone_energy = 0.0;
            double sticker_energy = 0.0;
            for (std::size_t m = 0; m < 3; ++m) {
                const double kappa = sticker_state.z[m] != 0 ? ref.backbone.bend.kappa_o : ref.backbone.bend.kappa_d;
                backbone_energy += validate::intramolecular_energy(ref, x[m], kappa);
                for (std::size_t n = m + 1; n < 3; ++n) {
                    backbone_energy += validate::wca_between(ref, x[m], x[n], &state.box);
                }
                sticker_energy += sticker_state.z[m] != 0 ? ref.stickers.dg0 : 0.0;
            }
            sticker_energy +=
                validate::edge_energy(ref, x[0], x[1], sticker_state.z[0], sticker_state.z[1], &state.box);
            sticker_energy +=
                validate::edge_energy(ref, x[1], x[2], sticker_state.z[1], sticker_state.z[2], &state.box);
            if (states == 7) {
                sticker_energy += validate::triplet_energy(ref, x[1], x[0], x[2], &state.box);
            }
            const double engine_backbone = engine.wca + engine.fene + engine.bend;
            CHECK_NEAR(backbone_energy, engine_backbone, 1e-11 * std::abs(engine_backbone));
            CHECK_NEAR(sticker_energy, engine_stickers, 1e-11 * (1.0 + std::abs(engine_stickers)));
            worst = test::worst_of(worst, std::abs(sticker_energy - engine_stickers));
            worst_backbone = test::worst_of(worst_backbone, std::abs(backbone_energy - engine_backbone));
        }
        test::note(std::format("lambda {}: largest backbone energy difference {:.2e}, sticker {:.2e}", lambda,
                               worst_backbone, worst));
    }
    // The attraction must be on in the second pass: 21 beads this close have dozens of pairs in its well.
    test::note(std::format("WCA term {:.6f} without the attraction, {:.6f} with it", pair_energy[0], pair_energy[1]));
    CHECK(pair_energy[1] < pair_energy[0] - 10.0);
}

MNEMO_TEST(reference_energy_matches_the_engine_on_ladders) {
    // Four and five molecules of the T4-T6 shape on a circle, neighbours 1 sigma apart and jostled, linked as an
    // open ladder and as a ring, in every combination of motif states, with the attraction off and on: the
    // reference Hamiltonian must give the engine's energies, U_3 at the centre of every O-O-O triplet included.
    for (const std::size_t count : {std::size_t{4}, std::size_t{5}}) {
        const model::ChainSpec spec{4, 1, 4};
        const model::Topology topology = model::make_uniform_topology(count, spec);
        core::State state;
        state.box = core::Box::cubic(12.0);
        state.resize(topology.bead_count());
        rng::Pcg32 random(11, count);
        const double radius = 0.5 / std::sin(std::numbers::pi / static_cast<double>(count));
        std::vector<std::vector<Vec>> x(count, std::vector<Vec>(spec.beads));
        for (std::size_t chain = 0; chain < count; ++chain) {
            const double angle = 2.0 * std::numbers::pi * static_cast<double>(chain) / static_cast<double>(count);
            for (std::size_t i = 0; i < spec.beads; ++i) {
                const std::size_t bead = spec.beads * chain + i;
                state.x[bead] = 0.97 * static_cast<double>(i) + 0.08 * (random.next_unit() - 0.5);
                state.y[bead] = radius * std::cos(angle) + 0.08 * (random.next_unit() - 0.5);
                state.z[bead] = radius * std::sin(angle) + 0.08 * (random.next_unit() - 0.5);
                x[chain][i] = {state.x[bead], state.y[bead], state.z[bead]};
            }
        }
        for (const double lambda : {0.0, 0.6}) {
            validate::ReferenceModel ref = tuned_model(spec);
            ref.backbone.attraction = {.lambda = lambda, .cutoff = 2.5};
            forces::ForceField field(topology, ref.backbone, simd::Isa::kScalar);
            stickers::StickerModel sticker_model(topology, ref.stickers, ref.backbone.bend);
            exec::Executor executor(1);
            for (const bool ring : {false, true}) {
                const std::size_t edges = ring ? count : count - 1;
                double worst = 0.0;
                for (std::uint32_t states = 0; states < (1U << count); ++states) {
                    stickers::StickerState sticker_state = stickers::make_sticker_state(count);
                    for (std::uint32_t m = 0; m < count; ++m) {
                        sticker_state.z[m] = static_cast<std::uint8_t>((states >> m) & 1U);
                    }
                    for (std::size_t e = 0; e < edges; ++e) {
                        sticker_state.graph.link(static_cast<std::uint32_t>(e),
                                                 static_cast<std::uint32_t>((e + 1) % count));
                    }
                    const forces::EnergyTerms engine = field.compute(state, sticker_state.z, executor);
                    const double engine_stickers = sticker_model.energy(state, sticker_state).total();
                    double backbone_energy = 0.0;
                    double sticker_energy = 0.0;
                    for (std::size_t m = 0; m < count; ++m) {
                        const double kappa =
                            sticker_state.z[m] != 0 ? ref.backbone.bend.kappa_o : ref.backbone.bend.kappa_d;
                        backbone_energy += validate::intramolecular_energy(ref, x[m], kappa);
                        for (std::size_t n = m + 1; n < count; ++n) {
                            backbone_energy += validate::wca_between(ref, x[m], x[n], &state.box);
                        }
                        sticker_energy += sticker_state.z[m] != 0 ? ref.stickers.dg0 : 0.0;
                    }
                    for (std::size_t e = 0; e < edges; ++e) {
                        const std::size_t a = e;
                        const std::size_t b = (e + 1) % count;
                        sticker_energy +=
                            validate::edge_energy(ref, x[a], x[b], sticker_state.z[a], sticker_state.z[b], &state.box);
                    }
                    for (std::size_t c = ring ? 0 : 1; c < (ring ? count : count - 1); ++c) {
                        const std::size_t left = (c + count - 1) % count;
                        const std::size_t right = (c + 1) % count;
                        if (sticker_state.z[left] != 0 && sticker_state.z[c] != 0 && sticker_state.z[right] != 0) {
                            sticker_energy += validate::triplet_energy(ref, x[c], x[left], x[right], &state.box);
                        }
                    }
                    const double engine_backbone = engine.wca + engine.fene + engine.bend;
                    CHECK_NEAR(backbone_energy, engine_backbone, 1e-11 * std::abs(engine_backbone));
                    CHECK_NEAR(sticker_energy, engine_stickers, 1e-11 * (1.0 + std::abs(engine_stickers)));
                    worst = test::worst_of(worst, std::abs(sticker_energy - engine_stickers));
                }
                test::note(std::format("{} molecules, {}, lambda {}: largest sticker energy difference {:.2e}", count,
                                       ring ? "ring" : "open ladder", lambda, worst));
            }
        }
    }
}

MNEMO_TEST(molecule_sampler_matches_quadrature) {
    // A chain of three beads (a motif of two, then a spacer): <|r_13|^2> and <cos> of the bend angle by
    // Metropolis against a quadrature over the two bond lengths and the angle between them.
    const model::ChainSpec spec{3, 1, 2};
    validate::ReferenceModel ref = tuned_model(spec);
    const double kappa = 3.0;
    const validate::ConformationPool pool =
        validate::sample_molecule(ref, kappa, {.samples = 20000, .sweeps_between = 20, .burn_in_sweeps = 2000, .seed = 3});
    std::vector<double> r2(pool.size());
    std::vector<double> cosine(pool.size());
    for (std::size_t i = 0; i < pool.size(); ++i) {
        const std::span<const Vec> x = pool[i];
        const Vec b1{x[1][0] - x[0][0], x[1][1] - x[0][1], x[1][2] - x[0][2]};
        const Vec b2{x[2][0] - x[1][0], x[2][1] - x[1][1], x[2][2] - x[1][2]};
        const Vec r{b1[0] + b2[0], b1[1] + b2[1], b1[2] + b2[2]};
        r2[i] = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
        cosine[i] = (b1[0] * b2[0] + b1[1] * b2[1] + b1[2] * b2[2]) /
                    std::sqrt((b1[0] * b1[0] + b1[1] * b1[1] + b1[2] * b1[2]) * (b2[0] * b2[0] + b2[1] * b2[1] + b2[2] * b2[2]));
    }
    const auto [mc_r2, se_r2] = batch_mean(r2, 20);
    const auto [mc_cos, se_cos] = batch_mean(cosine, 20);

    // The integrand in bond lengths b1, b2 and the angle theta between the bonds.
    const auto bond = [&](double b) {
        const double x2 = b * b / (ref.backbone.fene.r0 * ref.backbone.fene.r0);
        double u = -0.5 * ref.backbone.fene.k * ref.backbone.fene.r0 * ref.backbone.fene.r0 * std::log(1.0 - x2);
        if (b * b < std::cbrt(2.0)) {
            const double s6 = 1.0 / (b * b * b * b * b * b);
            u += 4.0 * (s6 * s6 - s6) + 1.0;
        }
        return b * b * std::exp(-u);
    };
    const double delta = ref.backbone.bend.delta;
    constexpr int kB = 240;
    constexpr int kTheta = 240;
    const double b_low = 0.75;
    const double b_high = 1.3;
    const double db = (b_high - b_low) / kB;
    std::vector<double> weights(kB);
    for (int i = 0; i < kB; ++i) {
        weights[static_cast<std::size_t>(i)] = bond(b_low + (i + 0.5) * db);
    }
    double z = 0.0;
    double sum_r2 = 0.0;
    double sum_cos = 0.0;
    for (int i = 0; i < kB; ++i) {
        const double b1 = b_low + (i + 0.5) * db;
        for (int k = 0; k < kB; ++k) {
            const double b2 = b_low + (k + 0.5) * db;
            const double radial = weights[static_cast<std::size_t>(i)] * weights[static_cast<std::size_t>(k)];
            for (int t = 0; t < kTheta; ++t) {
                const double theta = (t + 0.5) * std::numbers::pi / kTheta;
                const double c = std::cos(theta);
                const double d2 = b1 * b1 + b2 * b2 + 2.0 * b1 * b2 * c;
                double u = kappa * (1.0 - b1 * b2 * c / std::sqrt((b1 * b1 + delta * delta) * (b2 * b2 + delta * delta)));
                if (d2 < std::cbrt(2.0)) {
                    const double s6 = 1.0 / (d2 * d2 * d2);
                    u += 4.0 * (s6 * s6 - s6) + 1.0;
                }
                const double w = radial * std::sin(theta) * std::exp(-u);
                z += w;
                sum_r2 += w * d2;
                sum_cos += w * c;
            }
        }
    }
    test::note(std::format("<r13^2> {:.5f} +- {:.5f} (quadrature {:.5f}); <cos> {:.5f} +- {:.5f} (quadrature {:.5f})",
                           mc_r2, se_r2, sum_r2 / z, mc_cos, se_cos, sum_cos / z));
    CHECK(std::abs(mc_r2 - sum_r2 / z) < 4.0 * se_r2);
    CHECK(std::abs(mc_cos - sum_cos / z) < 4.0 * se_cos);
}

MNEMO_TEST(pair_integral_matches_radial_quadrature_without_excluded_volume) {
    // Without WCA and with A = 1 (D motifs) only the sticker distance matters:
    // J2 = integral over r < R_link of 4 pi r^2 exp(-(U_link - eps w) / kT), and V - B = V.
    const model::ChainSpec spec{4, 1, 4};
    validate::ReferenceModel ref = tuned_model(spec);
    ref.backbone.wca.epsilon = 0.0;
    const validate::PoolSpec d{
        .z = 0, .kappa = 2.0, .sampling = {.samples = 2000, .sweeps_between = 10, .burn_in_sweeps = 500, .seed = 5}};
    const core::Box box = core::Box::cubic(10.0);
    const validate::UnitTable table = validate::pair_integral_batches(
        ref, d, d, box, {.batches = 32, .samples_per_batch = 20000, .seed = 9, .threads = 4});
    const double ball = 4.0 / 3.0 * std::numbers::pi * std::pow(ref.stickers.link_r0, 3);
    const auto [mean, error] = [&] {
        std::vector<double> column;
        for (std::size_t u = 0; u < table.units(); ++u) {
            column.push_back(ball * table.row(u)[0]);
        }
        return batch_mean(column, column.size());
    }();
    const stickers::StickerParams& p = ref.stickers;
    double exact = 0.0;
    constexpr int kSteps = 200000;
    const double dr = p.link_r0 / kSteps;
    for (int i = 0; i < kSteps; ++i) {
        const double r = (i + 0.5) * dr;
        double u = p.g_bind - p.eps_dd * std::exp(-(r - p.well_center) * (r - p.well_center) / (2.0 * p.well_width * p.well_width));
        if (r > p.link_flat) {
            const double x = (r - p.link_flat) / (p.link_r0 - p.link_flat);
            u += -p.link_nu * std::log(1.0 - x * x);
        }
        exact += 4.0 * std::numbers::pi * r * r * std::exp(-u) * dr;
    }
    test::note(std::format("J2 {:.4f} +- {:.4f}, quadrature {:.4f}; V - B / V = {:.6f}", mean, error, exact,
                           table.means()[1]));
    CHECK(std::abs(mean - exact) < 4.0 * error);
    CHECK_NEAR(table.means()[1], 1.0, 1e-12);
}

MNEMO_TEST(ladder_integrals_factorise_without_excluded_volume) {
    // Without WCA, with A_OO = 1 and unit sticker separations (delta = 0), every added molecule is independent
    // but for U_3, whose angle is uniform: J_n = J2^(n-1) q^(n-2), q = exp(eps3) (1 - exp(-2 kappa_s)) / (2 kappa_s).
    const model::ChainSpec spec{4, 1, 4};
    validate::ReferenceModel ref = tuned_model(spec);
    ref.backbone.wca.epsilon = 0.0;
    ref.stickers.a0 = 1.0;
    ref.stickers.delta = 0.0;
    const validate::SamplerSettings sampling{.samples = 2000, .sweeps_between = 10, .burn_in_sweeps = 500, .seed = 6};
    const validate::LadderSettings settings{
        .max_length = 5, .trials = 32, .chains_per_batch = 400, .batches = 32, .seed = 8, .threads = 4};
    const validate::UnitTable table = validate::ladder_integral_batches(ref, 6.0, sampling, settings);
    const validate::LadderLayout layout{settings.max_length};
    const double q = std::exp(ref.stickers.eps3) * (1.0 - std::exp(-2.0 * ref.stickers.kappa_s)) / (2.0 * ref.stickers.kappa_s);
    for (std::size_t n = 3; n <= 5; ++n) {
        const validate::Interval ratio = validate::jackknife(
            {&table},
            [&, n](const auto& m) {
                return m[0][layout.path(n)] /
                       (std::pow(m[0][layout.path(2)], static_cast<double>(n - 1)) * std::pow(q, static_cast<double>(n - 2)));
            },
            0.99);
        test::note(std::format("J_{} / (J2^{} q^{}) = {:.4f} [{:.4f}, {:.4f}]", n, n - 1, n - 2, ratio.value, ratio.low,
                               ratio.high));
        CHECK(ratio.low < 1.0 && ratio.high > 1.0);
    }
}

MNEMO_TEST(ladder_counts_follow_links_rings_and_breaks) {
    validate::LadderCounts counts(4);
    counts.start({std::vector<std::uint8_t>(6, 1), {}});
    const auto value = [&](std::size_t column) { return counts.values()[column]; };
    const auto open = [](std::size_t n) { return validate::LadderCounts::open_column(n, 4); };
    const auto ring = [](std::size_t n) { return validate::LadderCounts::ring_column(n, 4); };
    CHECK(value(open(1)) == 6.0);
    using stickers::ReactionKind;
    counts.apply({1, 0, 1, ReactionKind::kLink});
    counts.apply({2, 1, 2, ReactionKind::kLink});
    counts.apply({3, 3, 4, ReactionKind::kLink});
    CHECK(value(open(1)) == 1.0 && value(open(2)) == 1.0 && value(open(3)) == 1.0);
    counts.apply({4, 0, 2, ReactionKind::kLink});  // closes 0-1-2 into a ring
    CHECK(value(open(3)) == 0.0 && value(ring(3)) == 1.0);
    counts.apply({5, 0, 1, ReactionKind::kUnlink});  // opens it again as 1-2-0
    CHECK(value(open(3)) == 1.0 && value(ring(3)) == 0.0);
    counts.apply({6, 4, 5, ReactionKind::kLink});
    CHECK(value(open(3)) == 2.0 && value(open(2)) == 0.0 && value(open(1)) == 0.0);
    CHECK_THROWS(counts.apply({7, 2, 3, ReactionKind::kUnlink}), std::runtime_error);  // not an edge
}

MNEMO_TEST(event_integration_counts_every_bound_step) {
    // A short two-molecule run with fast edge events: the bound steps that integrate_events finds in each of
    // its blocks must add up to those of the link-unlink intervals of the event log, counted directly.
    const test::TempDir dir("validate_pair");
    cli::Options options;
    options.command = cli::Command::kRun;
    options.quiet = true;
    options.system.chains = 2;
    options.system.beads_per_chain = 4;
    options.system.motifs_per_chain = 1;
    options.system.motif_length = 4;
    options.system.density = 0.03;
    options.system.start = cli::Start::kGas;
    options.integrator.thermostat = md::Thermostat::kLangevin;
    options.integrator.gamma = 0.5;
    options.stickers.eps_dd = 6.0;
    options.stickers.bond_rate = 50.0;
    options.stickers.switch_rate = 0.0;
    options.steps = 120000;
    options.traj_every = 0;
    options.thermo_every = 1000;
    options.out_dir = dir.path().string();
    CHECK(app::run_md(options) == 0);

    const std::uint64_t first = 1234;
    const std::uint64_t end = 120001;
    validate::PairStates states;
    const validate::UnitTable table = validate::integrate_events(dir.path() / "events.mnm", first, end, 7, states);
    double integrated = 0.0;
    for (std::size_t block = 0; block < table.units(); ++block) {
        const std::span<const double> row = table.row(block);
        double total = 0.0;
        for (const double v : row) {
            total += v;
        }
        CHECK_NEAR(total, 1.0, 1e-12);
        const std::uint64_t from = first + (end - first) * block / 7;
        const std::uint64_t to = first + (end - first) * (block + 1) / 7;
        integrated += static_cast<double>(to - from) * (row[4] + row[5] + row[6] + row[7]);
    }
    std::uint64_t bound_steps = 0;
    std::uint64_t linked_at = 0;
    bool linked = false;
    std::string stop;
    std::size_t events = 0;
    (void)analysis::replay_events(
        dir.path() / "events.mnm", [](std::uint64_t, const io::GraphSnapshot&) {},
        [&](const stickers::ReactionEvent& event) {
            ++events;
            if (event.kind == stickers::ReactionKind::kLink) {
                linked = true;
                linked_at = event.step;
            } else {
                linked = false;
                bound_steps += std::min(event.step, end) - std::min(std::max(linked_at, first), std::min(event.step, end));
            }
        },
        stop);
    if (linked) {
        bound_steps += end - std::min(std::max(linked_at, first), end);
    }
    test::note(std::format("{} events; {} bound steps of {}", events, bound_steps, end - first));
    CHECK(stop.empty());
    CHECK(events > 20);
    CHECK_NEAR(integrated, static_cast<double>(bound_steps), 1e-6);
}

MNEMO_TEST(statistics_quantiles_and_intervals) {
    CHECK_NEAR(validate::normal_quantile(0.975), 1.959963984540054, 1e-8);
    CHECK_NEAR(validate::normal_quantile(0.05), -1.6448536269514722, 1e-8);
    CHECK_NEAR(validate::student_quantile(0.975, 1.0), 12.70620473617471, 1e-9);
    CHECK_NEAR(validate::student_quantile(0.95, 2.0), 2.919985580355516, 1e-9);
    CHECK_NEAR(validate::student_quantile(0.975, 3.0), 3.182446305284263, 5e-3);
    CHECK_NEAR(validate::student_quantile(0.975, 4.0), 2.776445105197799, 1e-3);
    CHECK_NEAR(validate::student_quantile(0.95, 7.0), 1.894578605061305, 1e-3);
    CHECK_NEAR(validate::student_quantile(0.95, 15.0), 1.753050355692550, 1e-4);
    const std::vector<double> a{1.10, 1.02, 0.98, 1.05, 1.01};
    const std::vector<double> b{1.00, 1.00, 1.00, 1.00, 1.00};
    const validate::Interval change = validate::paired_relative_change(a, b, 0.90);
    CHECK_NEAR(change.value, 0.032, 1e-12);
    CHECK(change.low < 0.032 && change.high > 0.032);
    CHECK(validate::equivalence({0.0, -0.01, 0.02}, 0.05) == validate::Verdict::kPass);
    CHECK(validate::equivalence({0.0, -0.01, 0.07}, 0.05) == validate::Verdict::kInconclusive);
    CHECK(validate::equivalence({0.1, 0.06, 0.14}, 0.05) == validate::Verdict::kFail);
    CHECK(validate::equivalence({0.0, -0.17, 0.17}, 0.05) == validate::Verdict::kUnderpowered);
    CHECK(validate::equivalence({0.3, 0.06, 0.54}, 0.05) == validate::Verdict::kFail);  // wide, but wholly outside
    CHECK(validate::agreement({0.0, -0.005, 0.006}, 0.01) == validate::Verdict::kPass);
    CHECK(validate::agreement({0.007, 0.002, 0.012}, 0.01) == validate::Verdict::kFail);  // narrow, excludes 0
    CHECK(validate::agreement({0.0, -0.05, 0.06}, 0.01) == validate::Verdict::kUnderpowered);
    CHECK(validate::agreement({0.03, 0.005, 0.055}, 0.01) == validate::Verdict::kUnderpowered);  // excludes 0, wide
    CHECK(validate::agreement({0.03, 0.015, 0.045}, 0.01) == validate::Verdict::kFail);  // beyond the tolerance
    CHECK(validate::agreement({0.0, std::nan(""), std::nan("")}, 0.01) == validate::Verdict::kInconclusive);

    // The jackknife of a mean is the classical interval, s / sqrt(n) with t on n - 1 degrees of freedom; of a
    // difference of means of independent tables, Welch's.
    validate::UnitTable few(1);
    validate::UnitTable many(1);
    rng::Pcg32 random(4, 4);
    for (int u = 0; u < 400; ++u) {
        const double value = random.next_unit();
        (u < 25 ? few : many).add(std::array<double, 1>{value});
    }
    const auto spread = [](const validate::UnitTable& table) {
        const double mean = table.means()[0];
        double sum = 0.0;
        for (std::size_t u = 0; u < table.units(); ++u) {
            sum += (table.row(u)[0] - mean) * (table.row(u)[0] - mean);
        }
        return sum / static_cast<double>(table.units() - 1) / static_cast<double>(table.units());
    };
    const validate::Interval mean = validate::jackknife({&few}, [](const auto& m) { return m[0][0]; }, 0.95);
    CHECK_NEAR(mean.value, few.means()[0], 1e-15);
    CHECK_NEAR(mean.se, std::sqrt(spread(few)), 1e-13);
    CHECK_NEAR(mean.dof, 24.0, 1e-9);
    CHECK_NEAR(mean.high - mean.value, validate::student_quantile(0.975, 24.0) * mean.se, 1e-13);
    const validate::Interval difference =
        validate::jackknife({&few, &many}, [](const auto& m) { return m[0][0] - m[1][0]; }, 0.95);
    const double v_few = spread(few);
    const double v_many = spread(many);
    CHECK_NEAR(difference.se, std::sqrt(v_few + v_many), 1e-13);
    CHECK_NEAR(difference.dof, (v_few + v_many) * (v_few + v_many) / (v_few * v_few / 24.0 + v_many * v_many / 374.0),
               1e-7);
    validate::UnitTable single(1);
    single.add(std::array<double, 1>{1.0});
    CHECK(std::isnan(validate::jackknife({&single}, [](const auto& m) { return m[0][0]; }, 0.95).low));

    // Merging averages consecutive units: the blocks of each replica into the replica.
    const validate::UnitTable replicas = many.merged(25);
    CHECK(replicas.units() == 15);
    double first = 0.0;
    for (std::size_t u = 0; u < 25; ++u) {
        first += many.row(u)[0] / 25.0;
    }
    CHECK_NEAR(replicas.row(0)[0], first, 1e-15);
    CHECK_NEAR(replicas.means()[0], many.means()[0], 1e-14);
    CHECK_THROWS((void)many.merged(7), std::invalid_argument);
}

MNEMO_TEST(validation_cases_carry_the_attraction) {
    // Every run of T4-T6 and of the time-step test, and so every reference Hamiltonian of T4-T6 (the time-step
    // test compares runs and has none), has the attraction asked for, and none has one when it is off.
    const forces::AttractionParams attraction{.lambda = 0.65, .cutoff = 2.5};
    std::size_t runs = 0;
    const auto carries = [&](const cli::Options& o, bool reference = true) {
        ++runs;
        return o.force_field.attraction.lambda == 0.65 && o.force_field.attraction.cutoff == 2.5 &&
               (!reference || validate::reference_model(o).backbone.attraction.lambda == 0.65);
    };
    for (const validate::PairCase& pair : validate::pair_cases(1.0, attraction)) {
        CHECK(carries(pair.runs.options));
    }
    for (const validate::LadderTest& test :
         {validate::ordered_ladder_test(1.0, attraction), validate::control_ladder_test(1.0, attraction)}) {
        for (const validate::LadderCase& density : test.densities) {
            CHECK(carries(density.runs.options));
        }
    }
    cli::Options model;
    model.force_field.attraction = attraction;
    const validate::StepTest step = validate::step_test(1.0, model);
    CHECK(carries(step.melt, false) && carries(step.branch, false));
    CHECK(runs == 6 + 3 + 2 + 2);
    for (const validate::PairCase& pair : validate::pair_cases(1.0, {})) {
        CHECK(pair.runs.options.force_field.attraction.lambda == 0.0);
    }
    CHECK(validate::step_test(1.0, cli::Options{}).branch.force_field.attraction.lambda == 0.0);
}

MNEMO_TEST(validation_step_test_runs_the_model_of_the_command_line) {
    // The time-step test takes the system, force field, stickers, thermostat and dt of the command line, and sets
    // only its protocol: the lattice start, the sticker-free melt and the quench, lengths, outputs and threads.
    cli::Options model;
    model.command = cli::Command::kValidate;
    model.threads = 7;
    model.steps = 123;
    model.max_hours = 5.0;
    model.stress_every = 10;
    model.system.density = 0.70;
    model.system.jitter = 0.05;
    model.system.start = cli::Start::kGas;
    model.force_field.attraction = {.lambda = 0.65, .cutoff = 2.5};
    model.force_field.bend.kappa_d = 1.0;
    model.force_field.bend.kappa_o = 3.0;
    model.stickers.eps_oo = 4.5;
    model.integrator.dt = 0.004;
    model.integrator.thermostat = md::Thermostat::kLangevin;
    const validate::StepTest test = validate::step_test(1.0, model);
    CHECK(test.dt == 0.004);
    for (const cli::Options* o : {&test.melt, &test.branch}) {
        CHECK(o->command == cli::Command::kRun && o->threads == 1 && o->max_hours == 0.0);
        CHECK(o->system.density == 0.70 && o->system.jitter == 0.05 && o->system.start == cli::Start::kLattice);
        CHECK(o->force_field.attraction.lambda == 0.65 && o->force_field.bend.kappa_d == 1.0 &&
              o->force_field.bend.kappa_o == 3.0);
        CHECK(o->stickers.eps_oo == 4.5 && o->integrator.thermostat == md::Thermostat::kLangevin &&
              o->integrator.dt == 0.004);
    }
    CHECK(!test.melt.stickers.enabled && test.branch.stickers.enabled);
    CHECK(test.melt.steps == 75000 && test.melt.stress_every == 0 && test.melt.traj_every == 0);
}

MNEMO_TEST(validation_passes_simd_to_its_runs) {
    // The time-step test at the smallest length (two replicas, about 2200 steps each): every run it makes must
    // have been started with the -simd of the command.
    const test::TempDir dir("validate_simd");
    cli::Options options;
    options.command = cli::Command::kValidate;
    options.validate_tests = "dt";
    options.validate_scale = 1e-6;
    options.threads = 2;
    options.simd = "scalar";
    options.out_dir = dir.path().string();
    (void)app::run_validate(options);  // too short to pass; the runs are what is checked
    std::size_t runs = 0;
    std::size_t scalar = 0;
    for (const auto& entry : std::filesystem::recursive_directory_iterator(dir.path() / "runs")) {
        if (entry.path().filename() == "arg.in") {
            ++runs;
            std::ifstream in(entry.path());
            const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
            scalar += text.find("-simd=scalar\n") != std::string::npos ? 1 : 0;
        }
    }
    test::note(std::format("{} runs, {} with -simd=scalar", runs, scalar));
    CHECK(runs > 0 && scalar == runs);
}

MNEMO_TEST(validation_refuses_to_mix_attractions) {
    // A directory whose runs predate the attraction stamp (a scale stamp, no attraction stamp) holds runs without
    // the attraction: going on there with it is refused before any job starts, and so is a directory stamped with
    // another lambda.
    const test::TempDir dir("validate_stamp");
    std::ofstream(dir.path() / "validate_scale.txt") << "0.001\n";
    cli::Options options;
    options.command = cli::Command::kValidate;
    options.validate_tests = "t4";
    options.validate_scale = 0.001;
    options.out_dir = dir.path().string();
    options.force_field.attraction = {.lambda = 0.65, .cutoff = 2.5};
    CHECK_THROWS((void)app::run_validate(options), std::runtime_error);
    std::ofstream(dir.path() / "validate_attraction.txt") << "0.8 2.5\n";
    CHECK_THROWS((void)app::run_validate(options), std::runtime_error);
}

MNEMO_TEST(validation_refuses_to_mix_seeds) {
    // Runs made before the seed stamp have -validate-seed 0: another K in their directory is refused before any
    // job starts, and so is a K other than the stamped one.
    const test::TempDir dir("validate_seed_stamp");
    std::ofstream(dir.path() / "validate_scale.txt") << "0.001\n";
    cli::Options options;
    options.command = cli::Command::kValidate;
    options.validate_tests = "t4";
    options.validate_scale = 0.001;
    options.validate_seed = 2;
    options.out_dir = dir.path().string();
    CHECK_THROWS((void)app::run_validate(options), std::runtime_error);
    std::ofstream(dir.path() / "validate_seed.txt") << "3\n";
    CHECK_THROWS((void)app::run_validate(options), std::runtime_error);
}

MNEMO_TEST(validation_repeats_with_another_seed) {
    // Two time-step validations at the smallest length: the second, with -validate-seed 1, runs every replica with
    // its seed moved by 1000000 and is a repeat of the first (-validate-confirm); a repeat with the seed of the
    // validation it repeats is refused.
    const test::TempDir first("validate_repeat_a");
    const test::TempDir second("validate_repeat_b");
    const test::TempDir third("validate_repeat_c");
    const auto text_of = [](const std::filesystem::path& path) {
        std::ifstream in(path);
        return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    };
    cli::Options options;
    options.command = cli::Command::kValidate;
    options.validate_tests = "dt";
    options.validate_scale = 1e-6;
    options.threads = 2;
    options.out_dir = first.path().string();
    (void)app::run_validate(options);  // too short to pass; the seeds and the files are what is checked
    CHECK(std::filesystem::exists(first.path() / "verdicts.csv"));
    CHECK(text_of(first.path() / "runs" / "dt" / "r1" / "melt" / "arg.in").find("-seed=4001\n") != std::string::npos);
    options.validate_seed = 1;
    options.validate_confirm = first.path().string();
    options.out_dir = second.path().string();
    (void)app::run_validate(options);
    CHECK(text_of(second.path() / "runs" / "dt" / "r1" / "melt" / "arg.in").find("-seed=1004001\n") !=
          std::string::npos);
    CHECK(text_of(second.path() / "validate_seed.txt") == "1\n");
    CHECK(text_of(second.path() / "report.md").find("repeat of") != std::string::npos);
    options.validate_confirm = second.path().string();
    options.out_dir = third.path().string();
    CHECK_THROWS((void)app::run_validate(options), std::runtime_error);
}

}  // namespace mnemo

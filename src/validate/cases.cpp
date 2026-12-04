#include "validate/cases.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <span>

namespace mnemo::validate {
namespace {

// Steps of `time` tau0 at dt, times the scale, at least `minimum`.
std::uint64_t steps_of(double time, double dt, double scale, std::uint64_t minimum = 1000) {
    return std::max<std::uint64_t>(minimum, static_cast<std::uint64_t>(std::llround(scale * time / dt)));
}

// A dilute run of `molecules` molecules at `concentration` molecules per sigma^3 from the gas start: the
// Langevin control with a low friction for fast exploration (the equilibrium does not depend on it), fast
// edge events, motif states fixed unless a case sets a switch rate.
cli::Options dilute_run(std::size_t molecules, double concentration, std::uint8_t motif_state) {
    cli::Options o;
    o.command = cli::Command::kRun;
    o.quiet = true;
    o.threads = 1;
    o.system.chains = molecules;
    o.system.beads_per_chain = kMolecule.beads;
    o.system.motifs_per_chain = kMolecule.motifs;
    o.system.motif_length = kMolecule.motif_length;
    o.system.density = concentration * static_cast<double>(kMolecule.beads);
    o.system.start = cli::Start::kGas;
    o.system.start_motif_state = motif_state;
    o.force_field.bend = {.kappa_spacer = 0.0, .kappa_d = 2.0, .kappa_o = 20.0, .delta = 0.1};
    o.force_field.neighbor_skin = 1.0;  // few rebuilds in a dilute gas
    o.integrator.thermostat = md::Thermostat::kLangevin;
    o.integrator.gamma = 0.1;
    o.stickers.bond_rate = 50.0;
    o.stickers.switch_rate = 0.0;
    o.traj_every = 0;
    return o;
}

void set_length(cli::Options& o, double time, double burn_in_time, double scale, RunSet& runs) {
    o.steps = steps_of(time + burn_in_time, o.integrator.dt, scale);
    runs.burn_in = steps_of(burn_in_time, o.integrator.dt, scale, 100);
    o.thermo_every = std::max<std::size_t>(1, o.steps / 200);
    o.checkpoint_every = std::max<std::size_t>(1, o.steps / 10);
}

}  // namespace

std::vector<PairCase> pair_cases(double scale, const forces::AttractionParams& attraction) {
    constexpr double kPairBox = 8.0;     // sigma: V = 512, twice the molecules' largest extent
    constexpr double kPairTime = 1.0e5;  // tau0 per replica: about 1000 binding cycles
    constexpr double kPairBurnIn = 500.0;
    const double concentration = 2.0 / (kPairBox * kPairBox * kPairBox);
    std::vector<PairCase> cases;
    const auto add = [&](std::string name, std::string label, std::uint8_t z, cli::Options o, bool switching) {
        PairCase pair;
        pair.name = std::move(name);
        pair.label = std::move(label);
        pair.z = z;
        pair.switching = switching;
        pair.runs.name = pair.name;
        pair.runs.replicas = 8;
        pair.runs.seed_base = 1000 + 100 * cases.size();
        set_length(o, kPairTime, kPairBurnIn, scale, pair.runs);
        o.force_field.attraction = attraction;
        pair.runs.options = o;
        cases.push_back(std::move(pair));
    };

    cli::Options dd = dilute_run(2, concentration, 0);
    dd.stickers.eps_dd = 7.5;
    add("t4a", "D-D, A = 1", 0, dd, false);

    cli::Options oo = dilute_run(2, concentration, 1);
    oo.stickers.eps_oo = 10.5;
    add("t4b", "O-O with A_OO", 1, oo, false);

    cli::Options both = dilute_run(2, concentration, 0);
    both.force_field.bend.kappa_o = 8.0;
    both.stickers.eps_dd = 6.0;
    both.stickers.eps_do = 6.5;
    both.stickers.eps_oo = 9.0;
    both.stickers.dg0 = -2.5;
    both.stickers.switch_rate = 1.0;
    add("t4c", "D <-> O switching, every state", 0, both, true);

    cli::Options dpd = oo;
    dpd.integrator.thermostat = md::Thermostat::kDpd;
    dpd.integrator.gamma = 1.0;
    add("t4b_dpd", "O-O with A_OO, DPD thermostat", 1, dpd, false);

    for (const double dt : {0.01, 0.0025}) {
        cli::Options step = oo;
        step.integrator.dt = dt;
        add(std::format("t4b_dt{}", dt), std::format("O-O with A_OO, dt = {}", dt), 1, step, false);
    }
    return cases;
}

namespace {

// Densities `concentrations` with `replicas` replicas each (fewer than 100, so the seeds of two densities never
// meet).
LadderTest ladder_test(std::string name, std::string title, const cli::Options& base,
                       const std::vector<double>& concentrations, std::span<const std::size_t> replicas,
                       std::uint64_t seed_base, double scale) {
    constexpr double kLadderTime = 2.5e4;  // tau0 per replica
    constexpr double kLadderBurnIn = 2.5e3;
    constexpr double kFrameInterval = 50.0;
    LadderTest test;
    test.name = std::move(name);
    test.title = std::move(title);
    for (std::size_t d = 0; d < concentrations.size(); ++d) {
        LadderCase density;
        density.concentration = concentrations[d];
        density.name = std::format("{}_c{}", test.name, d);
        cli::Options o = base;
        o.system.density = concentrations[d] * static_cast<double>(kMolecule.beads);
        density.runs.name = density.name;
        density.runs.replicas = replicas[d];
        density.runs.seed_base = seed_base + 100 * d;
        set_length(o, kLadderTime, kLadderBurnIn, scale, density.runs);
        o.traj_every = std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(
                                                    std::max(scale, 1e-3) * kFrameInterval / o.integrator.dt)));
        density.runs.options = o;
        test.densities.push_back(std::move(density));
    }
    return test;
}

// c0 B ~ 0.03 for the excluded volume B ~ 36 sigma^3 of two of these molecules.
constexpr double kLowestConcentration = 8.4e-4;

// Replicas per density. The line through ln R_n gives its intercept the weights 1, 1/2, -1/2 at c0, 2 c0 and
// 4 c0 (2, -1 at c0 and 2 c0), and the counts fluctuate most at c0, where long ladders are rarest. From the
// spread between replicas in the runs of 31 Oct 2026 (8 per density), these numbers bring the expected 95 %
// half-width of the intercept to about 0.07 for ln R_4 of T5 and ln R_3 of T6, inside the tolerance of 0.1.
constexpr std::array<std::size_t, 3> kOrderedReplicas{32, 16, 8};
constexpr std::array<std::size_t, 2> kControlReplicas{32, 16};

}  // namespace

LadderTest ordered_ladder_test(double scale, const forces::AttractionParams& attraction) {
    cli::Options o = dilute_run(256, kLowestConcentration, 1);
    o.force_field.attraction = attraction;
    o.stickers.eps_oo = 9.5;
    o.stickers.eps3 = 3.2;
    o.stickers.kappa_s = 5.5;  // above (eps_oo + 2 eps3) / 3
    o.stickers.a0 = 0.2;
    return ladder_test("t5", "T5 Oosawa limit: O ladders against cluster integrals", o,
                       {kLowestConcentration, 2.0 * kLowestConcentration, 4.0 * kLowestConcentration},
                       kOrderedReplicas, 2000, scale);
}

LadderTest control_ladder_test(double scale, const forces::AttractionParams& attraction) {
    cli::Options o = dilute_run(256, kLowestConcentration, 1);
    o.force_field.attraction = attraction;
    o.stickers.eps_oo = 7.7;
    o.stickers.eps3 = 0.0;
    o.stickers.kappa_s = 0.0;
    o.stickers.a0 = 1.0;
    return ladder_test("t6", "T6 control architecture: kappa_s = eps3 = 0, A_OO = 1", o,
                       {kLowestConcentration, 2.0 * kLowestConcentration}, kControlReplicas, 3000, scale);
}

StepTest step_test(double scale, const cli::Options& model) {
    StepTest test;
    test.dt = model.integrator.dt;
    test.melt = model;
    test.melt.command = cli::Command::kRun;
    test.melt.quiet = true;
    test.melt.threads = 1;
    test.melt.continue_run = false;
    test.melt.from.clear();
    test.melt.max_hours = 0.0;
    test.melt.system.start = cli::Start::kLattice;
    test.melt.stickers.enabled = false;
    test.melt.steps = steps_of(test.melt_time, test.dt, scale);
    test.melt.thermo_every = std::max<std::size_t>(1, test.melt.steps / 100);
    test.melt.traj_every = 0;
    test.melt.stress_every = 0;
    test.melt.checkpoint_every = 0;
    test.branch = test.melt;
    test.branch.stickers.enabled = true;
    test.branch_time = std::max(scale * test.branch_time, 2.0);
    if (scale < 1.0) {
        test.replicas = std::max<std::size_t>(2, static_cast<std::size_t>(std::llround(scale * 16.0)));
    }
    return test;
}

ReferenceModel reference_model(const cli::Options& options) {
    ReferenceModel model;
    model.backbone = options.force_field;
    model.stickers = options.stickers;
    model.kt = options.integrator.kt;
    model.shape = molecule_shape(
        {options.system.beads_per_chain, options.system.motifs_per_chain, options.system.motif_length});
    return model;
}

core::Box run_box(const cli::Options& options) {
    const auto beads = static_cast<double>(options.system.chains * options.system.beads_per_chain);
    return core::Box::cubic(std::cbrt(beads / options.system.density));
}

}  // namespace mnemo::validate

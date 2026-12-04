// Step strain (src/md/strain, -strain-axis and -strain-hencky of -run): the map of the box, positions and velocities,
// its mechanical work against the virial, the options, and branches that start strained and continue.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "analysis/components.hpp"
#include "analysis/strain_response.hpp"
#include "app/commands.hpp"
#include "app/run_start.hpp"
#include "cli/options.hpp"
#include "cli/parse_arguments.hpp"
#include "core/state.hpp"
#include "exec/executor.hpp"
#include "forces/force_field.hpp"
#include "io/checkpoint.hpp"
#include "md/strain.hpp"
#include "md/velocities.hpp"
#include "model/lattice_init.hpp"
#include "model/topology.hpp"
#include "simd/isa.hpp"
#include "stickers/graph.hpp"
#include "stickers/model.hpp"
#include "stress/backbone.hpp"
#include "stress/tensor.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"

namespace mnemo {
namespace {

struct Melt {
    model::Topology topology;
    core::State state;
    stickers::StickerState stickers;
};

// 16 chains of 32 beads (4 motifs each) on a jittered lattice at density 0.85 with Maxwell-Boltzmann velocities,
// motif states D, O, O, D, O, O, ..., and every pair of stickers closer than 1.25 linked while both have a free
// slot: O-O edges, O-O-O triplets, and edges across the periodic boundary.
Melt linked_melt(std::uint64_t seed) {
    Melt melt{model::make_uniform_topology(16, {32, 4, 4}), {}, stickers::make_sticker_state(64)};
    melt.state = model::make_lattice_state(melt.topology, 0.85, 0.1, seed);
    md::assign_maxwell_boltzmann(melt.state, 1.0, 1.0, seed);
    const core::State& state = melt.state;
    const core::Box& box = state.box;
    for (std::uint32_t a = 0; a < 64; ++a) {
        melt.stickers.z[a] = a % 3 == 0 ? 0 : 1;
        for (std::uint32_t b = a + 1; b < 64; ++b) {
            const std::size_t i = melt.topology.motif_sticker[a];
            const std::size_t j = melt.topology.motif_sticker[b];
            const double dx = core::minimum_image(state.x[i] - state.x[j], box.lx, box.inv_lx);
            const double dy = core::minimum_image(state.y[i] - state.y[j], box.ly, box.inv_ly);
            const double dz = core::minimum_image(state.z[i] - state.z[j], box.lz, box.inv_lz);
            if (dx * dx + dy * dy + dz * dz < 1.25 * 1.25 && melt.stickers.graph.can_link(a, b)) {
                melt.stickers.graph.link(a, b);
            }
        }
    }
    return melt;
}

std::array<double, 3> separation(const core::State& state, std::size_t i, std::size_t j) {
    const core::Box& box = state.box;
    return {core::minimum_image(state.x[j] - state.x[i], box.lx, box.inv_lx),
            core::minimum_image(state.y[j] - state.y[i], box.ly, box.inv_ly),
            core::minimum_image(state.z[j] - state.z[i], box.lz, box.inv_lz)};
}

// sum_i m v_k^2 for k = x, y, z, with m = 1.
std::array<double, 3> twice_kinetic(const core::State& state) {
    std::array<double, 3> sums{};
    for (std::size_t i = 0; i < state.size(); ++i) {
        sums[0] += state.vx[i] * state.vx[i];
        sums[1] += state.vy[i] * state.vy[i];
        sums[2] += state.vz[i] * state.vz[i];
    }
    return sums;
}

forces::ForceFieldParams bending() {
    forces::ForceFieldParams params;
    params.bend = {.kappa_spacer = 0.5, .kappa_d = 1.0, .kappa_o = 3.0, .delta = 0.1};
    return params;
}

// A text file with its line ends as \n (arg.in is written in text mode, \r\n on Windows).
std::string text_of_file(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    std::ostringstream text;
    text << in.rdbuf();
    std::string content = text.str();
    std::erase(content, '\r');
    return content;
}

// The rows of a CSV table by column name (no quoted fields).
std::vector<std::map<std::string, std::string>> csv_rows(const std::filesystem::path& path) {
    std::istringstream text(text_of_file(path));
    const auto split = [](const std::string& line) {
        std::vector<std::string> fields;
        std::size_t start = 0;
        for (std::size_t comma = line.find(','); comma != std::string::npos; comma = line.find(',', start)) {
            fields.push_back(line.substr(start, comma - start));
            start = comma + 1;
        }
        fields.push_back(line.substr(start));
        return fields;
    };
    std::string line;
    std::getline(text, line);
    const std::vector<std::string> names = split(line);
    std::vector<std::map<std::string, std::string>> rows;
    while (std::getline(text, line)) {
        const std::vector<std::string> fields = split(line);
        CHECK(fields.size() == names.size());
        std::map<std::string, std::string> row;
        for (std::size_t k = 0; k < names.size(); ++k) {
            row[names[k]] = fields[k];
        }
        rows.push_back(std::move(row));
    }
    return rows;
}

// 512 beads with stickers that react often, a frame every 50 steps, a checkpoint every 100 and a stress row every 10.
cli::Options strain_run_options(const std::filesystem::path& out, std::size_t steps) {
    cli::Options options;
    options.command = cli::Command::kRun;
    options.system.chains = 16;
    options.force_field = bending();
    options.stickers.bond_rate = 20.0;
    options.stickers.switch_rate = 2.0;
    options.stickers.dg0 = 0.5;
    options.steps = steps;
    options.thermo_every = 50;
    options.traj_every = 50;
    options.checkpoint_every = 100;
    options.stress_every = 10;
    options.threads = 2;
    options.out_dir = out.string();
    options.quiet = true;
    return options;
}

}  // namespace

MNEMO_TEST(step_strain_maps_box_positions_and_velocities_and_undoes) {
    // F = diag(e^E, e^(-E/2), e^(-E/2)) along each axis: the box edges and every bond and tether (minimum image,
    // across the boundary too) map by F, the velocities by F^-T, the volume and the zero total momentum stay, and
    // -E after +E gives the state back.
    const Melt melt = linked_melt(5);
    const core::State& before = melt.state;
    const std::array<double, 3> p0 = md::total_momentum(before, 1.0);
    CHECK(std::abs(p0[0]) + std::abs(p0[1]) + std::abs(p0[2]) < 1e-11);
    const std::array<double, 3> s0 = twice_kinetic(before);
    double worst_map = 0.0;
    double worst_back = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
        const md::StepStrain strain{axis, 0.05};
        const std::array<double, 3> f = strain.stretch();
        const std::array<double, 3> g = strain.inverse_stretch();
        const auto a = static_cast<std::size_t>(axis);
        CHECK_NEAR(f[a], std::exp(0.05), 1e-15);
        CHECK_NEAR(f[(a + 1) % 3], std::exp(-0.025), 1e-15);
        CHECK_NEAR(f[0] * f[1] * f[2], 1.0, 1e-15);
        for (std::size_t k = 0; k < 3; ++k) {
            CHECK_NEAR(f[k] * g[k], 1.0, 1e-15);
        }
        core::State after = before;
        md::apply_step_strain(after, strain);
        CHECK(after.box == md::strained_box(before.box, strain));
        CHECK_NEAR(after.box.volume() / before.box.volume(), 1.0, 1e-14);
        const auto check_pair = [&](std::size_t i, std::size_t j) {
            const std::array<double, 3> s = separation(before, i, j);
            const std::array<double, 3> t = separation(after, i, j);
            for (std::size_t k = 0; k < 3; ++k) {
                worst_map = test::worst_of(worst_map, std::abs(t[k] - f[k] * s[k]));
            }
        };
        std::size_t crossing = 0;
        for (std::size_t c = 0; c < melt.topology.chain_count; ++c) {
            for (std::size_t i = melt.topology.chain_begin[c]; i + 1 < melt.topology.chain_begin[c + 1]; ++i) {
                check_pair(i, i + 1);
            }
        }
        for (std::uint32_t m = 0; m < 64; ++m) {
            for (const std::uint32_t partner : melt.stickers.graph.partners(m)) {
                if (partner != stickers::kNoMotif && partner > m) {
                    const std::size_t i = melt.topology.motif_sticker[m];
                    const std::size_t j = melt.topology.motif_sticker[partner];
                    check_pair(i, j);
                    crossing += std::abs(before.x[j] - before.x[i]) > 0.5 * before.box.lx ||
                                        std::abs(before.y[j] - before.y[i]) > 0.5 * before.box.ly ||
                                        std::abs(before.z[j] - before.z[i]) > 0.5 * before.box.lz
                                    ? 1
                                    : 0;
                }
            }
        }
        CHECK(crossing > 0);
        for (std::size_t i = 0; i < before.size(); ++i) {
            CHECK(after.vx[i] == g[0] * before.vx[i] && after.vy[i] == g[1] * before.vy[i] &&
                  after.vz[i] == g[2] * before.vz[i]);
        }
        const std::array<double, 3> p1 = md::total_momentum(after, 1.0);
        CHECK(std::abs(p1[0]) + std::abs(p1[1]) + std::abs(p1[2]) < 1e-11);
        // m v_k^2 sums: e^(-2E) of themselves along the axis, e^E across it.
        const std::array<double, 3> s1 = twice_kinetic(after);
        for (std::size_t k = 0; k < 3; ++k) {
            CHECK_NEAR(s1[k] / s0[k], g[k] * g[k], 1e-14);
        }
        md::apply_step_strain(after, md::StepStrain{axis, -0.05});
        CHECK_NEAR(after.box.lx, before.box.lx, 1e-14 * before.box.lx);
        CHECK_NEAR(after.box.ly, before.box.ly, 1e-14 * before.box.ly);
        CHECK_NEAR(after.box.lz, before.box.lz, 1e-14 * before.box.lz);
        for (std::size_t i = 0; i < before.size(); ++i) {
            for (const double d : {after.x[i] - before.x[i], after.y[i] - before.y[i], after.z[i] - before.z[i],
                                   after.vx[i] - before.vx[i], after.vy[i] - before.vy[i],
                                   after.vz[i] - before.vz[i]}) {
                worst_back = test::worst_of(worst_back, std::abs(d));
            }
        }
    }
    test::note(std::format("separations against F s: {:.1e}; -E after +E: {:.1e}", worst_map, worst_back));
    CHECK(worst_map < 1e-12);
    CHECK(worst_back < 1e-12);
    CHECK(!(md::StepStrain{1, 0.0}.active()));
    CHECK_THROWS((void)(md::StepStrain{3, 0.1}.stretch()), std::invalid_argument);
}

MNEMO_TEST(step_strain_work_equals_minus_v_n_of_every_term) {
    // dU/dE of F(E) along each axis, from the engine's own energies on states made by apply_step_strain, must equal
    // -V N_conf = -(W_aa - (W_bb + W_cc) / 2), W the configurational virial of every term (docs/stress.md): the sign
    // and the factor of the step strain's N, plan section 8. The h2 sticker set (eps_oo 5, a0 0.1, eps3 6, kappa_s
    // 6) on a linked melt has O-O edges with A_OO, U_3 triplets and edges across the boundary. Once more with the
    // attraction, r_c where no pair comes within 1e-4 of it (the largest strain below, 2e-5, moves a pair near r_c
    // by about 5e-5).
    const Melt melt = linked_melt(17);
    exec::Executor executor(2);
    stickers::StickerParams h2;
    h2.eps_oo = 5.0;
    h2.a0 = 0.1;
    h2.eps3 = 6.0;
    h2.kappa_s = 6.0;
    const forces::ForceFieldParams plain = bending();
    const stickers::StickerModel model(melt.topology, h2, plain.bend);
    const test::ClearCutoff clear = test::cutoff_clear_of_pairs(melt.state, 2.3, 2.7);
    CHECK(clear.gap > 1e-4);
    forces::ForceFieldParams attractive = plain;
    attractive.attraction = {.lambda = 0.65, .cutoff = clear.cutoff};

    std::size_t oo_edges = 0;
    std::size_t triplets = 0;
    for (std::uint32_t m = 0; m < 64; ++m) {
        std::size_t o_partners = 0;
        for (const std::uint32_t partner : melt.stickers.graph.partners(m)) {
            if (partner != stickers::kNoMotif && melt.stickers.z[m] != 0 && melt.stickers.z[partner] != 0) {
                ++o_partners;
                oo_edges += partner > m ? 1 : 0;
            }
        }
        triplets += o_partners == 2 ? 1 : 0;
    }
    CHECK(oo_edges >= 3 && triplets >= 1);

    double worst = 0.0;
    for (const forces::ForceFieldParams& field_params : {plain, attractive}) {
        forces::ForceField field(melt.topology, field_params, simd::Isa::kScalar);
        core::State evaluated = melt.state;
        (void)field.compute(evaluated, melt.stickers.z, executor);
        const stress::BackboneVirial backbone = stress::backbone_virial(
            melt.topology, field.params(), field.neighbor_list(), evaluated, melt.stickers.z, executor);
        stress::Tensor w = backbone.wca;
        w += backbone.fene;
        w += backbone.bend;
        w += model.virial(evaluated, melt.stickers);
        double largest = 0.0;
        for (const double value : w.value) {
            largest = test::worst_of(largest, std::abs(value));
        }
        for (int axis = 0; axis < 3; ++axis) {
            const auto energy_at = [&](double hencky) {
                core::State probe = melt.state;
                md::apply_step_strain(probe, md::StepStrain{axis, hencky});
                const forces::EnergyTerms backbone_energy = field.compute(probe, melt.stickers.z, executor);
                return backbone_energy.wca + backbone_energy.fene + backbone_energy.bend +
                       model.energy(probe, melt.stickers).total();
            };
            constexpr double h = 1e-5;
            const double slope =
                (8.0 * (energy_at(h) - energy_at(-h)) - (energy_at(2.0 * h) - energy_at(-2.0 * h))) / (12.0 * h);
            const auto a = static_cast<std::size_t>(axis);
            const double expected = -(w(a, a) - 0.5 * (w((a + 1) % 3, (a + 1) % 3) + w((a + 2) % 3, (a + 2) % 3)));
            worst = test::worst_of(worst, std::abs(slope - expected) / largest);
        }
    }
    test::note(std::format("{} O-O edges, {} U_3 triplets; |dU/dE + V N_conf| / max |W| = {:.1e} (r_c {:.6f}, "
                           "{:.1e} from the nearest pair)",
                           oo_edges, triplets, worst, clear.cutoff, clear.gap));
    CHECK(worst < 1e-7);
}

MNEMO_TEST(step_strain_options_go_through_arg_in_and_refusals_hold) {
    cli::Options options;
    cli::apply_arg_text("-run\n-from=parent/checkpoint.mnm\n-strain-axis=z\n-strain-hencky=-0.025\n", "test", options);
    CHECK(options.strain.axis == 2 && options.strain.hencky == -0.025);
    cli::validate(options);
    const std::string text = cli::format_arg_file(options);
    CHECK(text.find("-strain-axis=z\n") != std::string::npos);
    CHECK(text.find("-strain-hencky=-0.025\n") != std::string::npos);
    cli::Options back;
    cli::apply_arg_text(text, "arg.in", back);
    CHECK(back.strain.axis == 2 && back.strain.hencky == -0.025);

    // Without a strain neither line is written, so the arg.in of every other run reads as before; an axis alone is
    // no strain.
    cli::Options unstrained;
    unstrained.command = cli::Command::kRun;
    unstrained.strain.axis = 1;
    CHECK(cli::format_arg_file(unstrained).find("-strain-") == std::string::npos);

    cli::Options no_from;
    cli::apply_arg_text("-run\n-strain-hencky=0.05\n", "test", no_from);
    CHECK_THROWS(cli::validate(no_from), std::invalid_argument);
    no_from.continue_run = true;  // a branch that goes on has its strain in arg.in
    cli::validate(no_from);
    cli::Options large = options;
    large.strain.hencky = 0.6;
    CHECK_THROWS(cli::validate(large), std::invalid_argument);
    cli::Options other = options;
    other.command = cli::Command::kAnalyze;
    other.analyze_dir = "run";
    CHECK_THROWS(cli::validate(other), std::invalid_argument);
    cli::Options axis;
    CHECK_THROWS(cli::apply_arg_text("-strain-axis=w\n", "test", axis), std::invalid_argument);
}

MNEMO_TEST(step_strain_refuses_bonds_stretched_to_their_limit) {
    app::LongestBonds bonds;
    bonds.fene = 1.4;
    bonds.tether = 1.45;
    app::require_strained_bonds_fit(bonds, 1.5, 1.5, true);
    bonds.fene = 1.5;
    CHECK_THROWS(app::require_strained_bonds_fit(bonds, 1.5, 1.5, true), std::runtime_error);
    bonds.fene = 1.4;
    bonds.tether = 1.5;
    CHECK_THROWS(app::require_strained_bonds_fit(bonds, 1.5, 1.5, true), std::runtime_error);
    app::require_strained_bonds_fit(bonds, 1.5, 1.5, false);  // without stickers a tether holds nothing

    // The longest bond and tether of a melt, through the minimum image; E = 0.45 stretches bonds of about 1.06
    // along x beyond R0.
    const Melt melt = linked_melt(3);
    const app::LongestBonds longest = app::longest_bonds(melt.topology, melt.state, &melt.stickers.graph);
    CHECK(longest.fene > 0.9 && longest.fene < 1.3);
    CHECK(longest.tether > 0.5 && longest.tether < 1.25);
    const app::LongestBonds no_graph = app::longest_bonds(melt.topology, melt.state, nullptr);
    CHECK(no_graph.fene == longest.fene && no_graph.tether == 0.0);
    core::State stretched = melt.state;
    md::apply_step_strain(stretched, md::StepStrain{0, 0.45});
    CHECK_THROWS(app::require_strained_bonds_fit(app::longest_bonds(melt.topology, stretched, &melt.stickers.graph),
                                                 1.5, 1.5, true),
                 std::runtime_error);
}

MNEMO_TEST(step_strain_branch_starts_strained_and_continues_bit_for_bit) {
    // A branch -from a parent's checkpoint with E = 0.05 along y: its box is the parent's strained, its arg.in holds
    // the strain and its log says so. In two pieces (-from, then -continue) it is the same run bit for bit: the strain
    // is applied once. A strained checkpoint is no start for another -from, and the branch does not go on without
    // its strain options.
    const test::TempDir dir("strain");
    const std::filesystem::path parent = dir.path() / "parent";
    CHECK(app::run_md(strain_run_options(parent, 200)) == 0);
    const io::Checkpoint origin = io::read_checkpoint(parent / io::kCheckpointName);
    const md::StepStrain strain{1, 0.05};
    const auto branch = [&](const std::filesystem::path& out, std::size_t steps) {
        cli::Options options = strain_run_options(out, steps);
        options.from = (parent / io::kCheckpointName).string();
        options.strain = strain;
        return options;
    };
    const std::filesystem::path straight = dir.path() / "straight";
    CHECK(app::run_md(branch(straight, 150)) == 0);
    const io::Checkpoint end = io::read_checkpoint(straight / io::kCheckpointName);
    CHECK(end.step == 350);
    CHECK(end.state.box == md::strained_box(origin.state.box, strain));
    const std::string arg_in = text_of_file(straight / "arg.in");
    CHECK(arg_in.find("-strain-axis=y\n") != std::string::npos);
    CHECK(arg_in.find("-strain-hencky=0.05\n") != std::string::npos);
    const std::string log = text_of_file(straight / "mnemo.log");
    CHECK(log.find("# step strain: Hencky 0.05 along y") != std::string::npos);

    const std::filesystem::path pieces = dir.path() / "pieces";
    CHECK(app::run_md(branch(pieces, 50)) == 0);
    cli::Options more = branch(pieces, 150);
    more.continue_run = true;
    CHECK(app::run_md(more) == 0);
    const io::Checkpoint split = io::read_checkpoint(pieces / io::kCheckpointName);
    CHECK(split.step == end.step);
    CHECK(split.state.box == end.state.box);
    CHECK(split.state.x == end.state.x && split.state.y == end.state.y && split.state.z == end.state.z);
    CHECK(split.state.vx == end.state.vx && split.state.vy == end.state.vy && split.state.vz == end.state.vz);
    CHECK(split.stickers.z == end.stickers.z);

    cli::Options again = branch(dir.path() / "again", 50);
    again.from = (straight / io::kCheckpointName).string();
    CHECK_THROWS(app::run_md(again), std::runtime_error);
    cli::Options unstrained = strain_run_options(dir.path() / "plain", 50);
    unstrained.from = (straight / io::kCheckpointName).string();
    CHECK_THROWS(app::run_md(unstrained), std::runtime_error);
    cli::Options dropped = strain_run_options(pieces, 200);
    dropped.from = (parent / io::kCheckpointName).string();
    dropped.continue_run = true;
    CHECK_THROWS(app::run_md(dropped), std::runtime_error);
}

MNEMO_TEST(strain_bins_are_rows_before_half_a_tau0_then_octaves) {
    const analysis::StrainBins bins(0.05);
    CHECK(bins.single_rows() == 10);
    CHECK(bins.index(0.0) == 0 && bins.index(0.15) == 3 && bins.index(0.45) == 9);
    CHECK(bins.index(0.5) == 10 && bins.index(0.995) == 10 && bins.index(1.0) == 11 && bins.index(1000.0) == 20);
    // Lags are steps times dt, which can round just below an edge.
    CHECK(bins.index(100 * 0.005) == 10 && bins.index(199 * 0.005) == 10 && bins.index(200 * 0.005) == 11);
    CHECK(bins.index(0.5 * (1.0 - 1e-12)) == 10);
    CHECK(bins.index(-0.05) == analysis::StrainBins::npos);
    CHECK(bins.single_row(9) && !bins.single_row(10));
    CHECK_NEAR(bins.lo(3), 0.15, 1e-15);
    CHECK(bins.lo(10) == 0.5 && bins.hi(10) == 1.0 && bins.lo(20) == 512.0 && bins.hi(20) == 1024.0);
    CHECK_THROWS(analysis::StrainBins(0.0), std::invalid_argument);
}

MNEMO_TEST(pair_response_recovers_g_and_the_even_part_from_synthetic_branches) {
    // N+- = N0 -+ 3 G E + c E^2 with a known G(t) and a background N0(t) that drifts: G comes back from the
    // difference, -c E / 3 from the even part, whatever N0 does; rows are matched by step, so a row missing in one
    // branch or in the run without strain drops out of the bins that need it.
    constexpr double kE = 0.05;
    constexpr double kC = 4.0;
    constexpr std::uint64_t kStart = 1000;
    constexpr double kDt = 0.005;
    const auto g_of = [](double t) { return 10.0 * std::exp(-t) + 0.1; };
    const auto n0_of = [](double t) { return 0.3 * std::sin(t) + 0.01 * t; };
    analysis::AxisSeries plus;
    analysis::AxisSeries minus;
    analysis::AxisSeries zero;
    for (std::uint64_t step = 0; step <= kStart + 4000; step += 10) {
        const double t = static_cast<double>(step) * kDt - static_cast<double>(kStart) * kDt;
        const double n0 = n0_of(t);
        if (step % 70 != 0) {  // the run without strain misses a row now and then
            zero.steps.push_back(step);
            zero.n.push_back(n0);
            zero.n_dpd.push_back(n0);
            zero.temperature.push_back(1.0);
        }
        if (step < kStart || step == kStart + 1230) {  // the branches start at kStart; -E misses one row
            continue;
        }
        const double dpd = 0.02 * std::cos(3.0 * t);
        plus.steps.push_back(step);
        plus.n.push_back(n0 - 3.0 * g_of(t) * kE + kC * kE * kE);
        plus.n_dpd.push_back(plus.n.back() + dpd);
        plus.temperature.push_back(1.0);
        if (step != kStart + 1240) {
            minus.steps.push_back(step);
            minus.n.push_back(n0 + 3.0 * g_of(t) * kE + kC * kE * kE);
            minus.n_dpd.push_back(minus.n.back() + dpd);
            minus.temperature.push_back(1.0);
        }
    }
    const analysis::StrainBins bins(10 * kDt);
    const std::vector<analysis::PairBinValue> values =
        analysis::pair_response(bins, plus, minus, &zero, kStart, kDt, kE);
    CHECK(values.size() == bins.index(20.0) + 1);
    double worst = 0.0;
    for (std::size_t b = 0; b < values.size(); ++b) {
        // The mean of G over the shared rows of the bin.
        double expected = 0.0;
        std::size_t rows = 0;
        std::size_t even_rows = 0;
        for (std::size_t i = 0; i < plus.steps.size(); ++i) {
            const double t = static_cast<double>(plus.steps[i] - kStart) * kDt;
            const bool shared = std::find(minus.steps.begin(), minus.steps.end(), plus.steps[i]) != minus.steps.end();
            if (bins.index(t) == b && shared) {
                expected += g_of(t);
                ++rows;
                even_rows += plus.steps[i] % 70 != 0 ? 1 : 0;
            }
        }
        CHECK(values[b].rows == rows && values[b].even_rows == even_rows);
        worst = test::worst_of(worst, std::abs(values[b].g - expected / static_cast<double>(rows)));
        worst = test::worst_of(worst, std::abs(values[b].g_dpd - values[b].g));
        if (even_rows > 0) {
            worst = test::worst_of(worst, std::abs(values[b].g_even - (-kC * kE / 3.0)));
        } else {
            CHECK(std::isnan(values[b].g_even));  // a single row the run without strain lacks
        }
    }
    test::note(std::format("{} bins; worst error of G, G_dpd and the even part {:.1e}", values.size(), worst));
    CHECK(worst < 1e-10);
    const std::vector<analysis::PairBinValue> alone = analysis::pair_response(bins, plus, minus, nullptr, kStart, kDt, kE);
    CHECK(alone.front().even_rows == 0 && std::isnan(alone.front().g_even) && alone.front().g == values.front().g);
    CHECK_THROWS((void)analysis::pair_response(bins, minus, plus, nullptr, kStart, kDt, -kE), std::invalid_argument);
}

MNEMO_TEST(bootstrap_bins_resample_replica_labels) {
    // Four replicas of two pairs each, every value of replica k equal to k + 1 in bin 0; in bin 1 one value is
    // missing and the rest are 5. The mean counts pairs; the resamples draw replicas, so a bin where every replica
    // agrees has no spread, and one seed gives one answer.
    std::vector<std::vector<double>> values;
    std::vector<std::size_t> labels;
    for (std::size_t k = 0; k < 4; ++k) {
        for (std::size_t pair = 0; pair < 2; ++pair) {
            values.push_back({static_cast<double>(k + 1), k == 3 && pair == 1 ? std::nan("") : 5.0});
            labels.push_back(k);
        }
    }
    const std::vector<analysis::BinEstimate> estimate = analysis::bootstrap_bins(values, labels, 4000, 3);
    CHECK(estimate.size() == 2);
    CHECK(estimate[0].pairs == 8 && estimate[0].replicas == 4);
    CHECK_NEAR(estimate[0].mean, 2.5, 1e-15);
    CHECK(estimate[0].low >= 1.0 && estimate[0].low < 2.0 && estimate[0].high > 3.0 && estimate[0].high <= 4.0);
    // The se of the mean of 4 replicas of spread sqrt(5/4): sqrt(1.25 / 4) = 0.56.
    CHECK_NEAR(estimate[0].se, std::sqrt(1.25 / 4.0), 0.03);
    CHECK(estimate[1].pairs == 7 && estimate[1].replicas == 4);
    CHECK(estimate[1].mean == 5.0 && estimate[1].low == 5.0 && estimate[1].high == 5.0 && estimate[1].se == 0.0);
    const std::vector<analysis::BinEstimate> again = analysis::bootstrap_bins(values, labels, 4000, 3);
    CHECK(again[0].low == estimate[0].low && again[0].high == estimate[0].high);
    const std::vector<analysis::BinEstimate> none = analysis::bootstrap_bins(values, labels, 0, 3);
    CHECK(none[0].mean == 2.5 && std::isnan(none[0].low));
}

MNEMO_TEST(ring_winding_finds_rings_that_wind_round_the_box) {
    // Four single-motif chains whose O stickers make a ring: 5 sigma apart along x in a box of 20 the ring closes
    // through the boundary and winds once along x; on a unit square it does not wind; a path never does.
    const model::Topology topology = model::make_uniform_topology(4, {8, 1, 4});
    io::Frame frame = test::empty_frame(topology, 100);
    frame.has_graph = true;
    frame.graph.z = {1, 1, 1, 1};
    frame.graph.edges = {{0, 1}, {0, 3}, {1, 2}, {2, 3}};
    for (std::uint32_t m = 0; m < 4; ++m) {
        test::place_motif(frame, topology, m, 5.0 * m + 1.0, 3.0);
    }
    const auto winding_of_largest = [&topology](const io::Frame& f) {
        const analysis::OComponents components(topology, f, 0, f.step);
        CHECK(!components.components().empty());
        return analysis::ring_winding(topology, f, components.components().front());
    };
    CHECK((winding_of_largest(frame) == std::array<int, 3>{1, 0, 0}));
    const std::array<std::array<double, 2>, 4> square{{{2.0, 2.0}, {3.0, 2.0}, {3.0, 3.0}, {2.0, 3.0}}};
    for (std::uint32_t m = 0; m < 4; ++m) {
        test::place_motif(frame, topology, m, square[m][0], square[m][1]);
    }
    CHECK((winding_of_largest(frame) == std::array<int, 3>{0, 0, 0}));
    frame.graph.edges = {{0, 1}, {1, 2}, {2, 3}};
    for (std::uint32_t m = 0; m < 4; ++m) {
        test::place_motif(frame, topology, m, 5.0 * m + 1.0, 3.0);
    }
    CHECK((winding_of_largest(frame) == std::array<int, 3>{0, 0, 0}));
}

MNEMO_TEST(strain_response_reads_pairs_of_branches_and_writes_its_tables) {
    // A parent run, its checkpoint at step 200 copied as the branch point, the parent going on to step 300, and pairs
    // of +-0.05 branches along x and y from that checkpoint over 100 steps (0.5 tau0). A third line names branches that
    // never ran, as when a strain was refused: that pair is left out and said so.
    const test::TempDir dir("strain_response");
    const std::filesystem::path parent = dir.path() / "parent";
    CHECK(app::run_md(strain_run_options(parent, 200)) == 0);
    const std::filesystem::path branch_point = dir.path() / "checkpoint_tw200.mnm";
    std::filesystem::copy_file(parent / io::kCheckpointName, branch_point);
    cli::Options more = strain_run_options(parent, 300);
    more.continue_run = true;
    CHECK(app::run_md(more) == 0);
    for (int axis = 0; axis < 2; ++axis) {
        for (const double hencky : {0.05, -0.05}) {
            cli::Options branch =
                strain_run_options(dir.path() / std::format("{}{}", hencky > 0.0 ? "plus" : "minus", axis), 100);
            branch.from = branch_point.string();
            branch.strain = {axis, hencky};
            CHECK(app::run_md(branch) == 0);
        }
    }
    std::ofstream(dir.path() / "pairs.txt") << "# plus minus zero label group\n"
                                              "plus0 minus0 parent r0 test/A\n"
                                              "plus1 minus1 parent r1 test/A   # along y\n"
                                              "plus9 minus9 parent r2 test/B\n";
    cli::Options options;
    options.command = cli::Command::kStrainResponse;
    options.strain_pairs = (dir.path() / "pairs.txt").string();
    options.out_dir = (dir.path() / "out").string();
    options.threads = 2;
    options.quiet = true;
    CHECK(app::run_strain_response(options) == 0);

    const auto response = csv_rows(dir.path() / "out" / "strain_response.csv");
    std::size_t curves_at_zero = 0;
    for (const auto& row : response) {
        CHECK(row.at("hencky") == "0.05");
        CHECK(row.at("group") == "test" || row.at("group") == "test/A");
        if (row.at("bin") == "0") {
            ++curves_at_zero;
            CHECK(row.at("pairs") == "2" && row.at("replicas") == "2" && row.at("even_pairs") == "2");
            const double g = std::stod(row.at("g"));
            const double even = std::stod(row.at("g_even"));
            test::note(std::format("{}: G at the strain {:.4g} [{}, {}], even part {:.3g}", row.at("group"), g,
                                   row.at("g_low"), row.at("g_high"), even));
            CHECK(g > 10.0 && std::abs(even) < 0.3 * g);
        }
    }
    CHECK(curves_at_zero == 2);
    const auto pairs = csv_rows(dir.path() / "out" / "strain_pairs.csv");
    std::size_t left_out = 0;
    std::size_t bins_of_line_two = 0;
    for (const auto& row : pairs) {
        left_out += row.at("status").starts_with("left out") ? 1 : 0;
        bins_of_line_two += row.at("line") == "3" && row.at("status") == "ok" ? 1 : 0;
        if (row.at("line") == "3" && row.at("bin") == "0") {
            CHECK(row.at("axis") == "y" && row.at("start_step") == "200" && row.at("age") != "nan");
        }
    }
    CHECK(left_out == 1);
    CHECK(bins_of_line_two == 11);  // the 10 rows before 0.5 tau0 and the bin [0.5, 1)
    const auto heat = csv_rows(dir.path() / "out" / "strain_heat.csv");
    CHECK(heat.size() == 2 * 11);
    double hottest = 0.0;
    for (const auto& row : heat) {
        CHECK(row.at("t_zero") != "nan" && row.at("t_minus") != "nan");
        const double zero = std::stod(row.at("t_zero"));
        hottest = test::worst_of(hottest, std::abs(std::stod(row.at("t_plus")) - zero) / zero);
        hottest = test::worst_of(hottest, std::abs(std::stod(row.at("t_minus")) - zero) / zero);
    }
    // The parent is a lattice start 1 tau0 old at density 0.85, still hot and stiff (G at the strain above 100), so
    // E = 0.05 puts about 0.6 kT per bead into its bonds, displaced all in phase; most of it shows as kinetic energy
    // a quarter of a bond period later. The bound only catches a strain that does not keep the energy finite.
    test::note(std::format("kinetic T of the branches against the parent: {} at the strain, largest |T - T0| / T0 "
                           "{:.3f} in the first 0.5 tau0",
                           heat.front().at("t_zero"), hottest));
    CHECK(hottest > 0.0 && hottest < 1.0);
    const auto checks = csv_rows(dir.path() / "out" / "strain_checks.csv");
    CHECK(checks.size() == 2);
    for (const auto& row : checks) {
        CHECK(row.at("frames") == "2" && row.at("s_zero") != "nan" && row.at("largest_zero") != "nan");
    }
}

}  // namespace mnemo

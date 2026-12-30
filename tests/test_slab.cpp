#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "analysis/density_profile.hpp"
#include "app/commands.hpp"
#include "app/run_start.hpp"
#include "cli/options.hpp"
#include "cli/parse_arguments.hpp"
#include "core/state.hpp"
#include "io/checkpoint.hpp"
#include "io/frame_codec.hpp"
#include "io/record.hpp"
#include "model/lattice_init.hpp"
#include "model/slab_init.hpp"
#include "model/topology.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"

namespace mnemo {
namespace {

// 64 chains of 16 beads with two motifs each, at density 0.25 over a box three times longer than wide, the
// block at 0.85. The box is 11.09 x 11.09 x 33.27; the block has rows of 11 sites 1.008 apart, layers 1.157
// apart, 8 full layers of 121 beads and a top layer of 56.
cli::SystemOptions slab_system() {
    cli::SystemOptions system;
    system.chains = 64;
    system.beads_per_chain = 16;
    system.motifs_per_chain = 2;
    system.motif_length = 4;
    system.density = 0.25;
    system.box_ratio = 3.0;
    system.slab_density = 0.85;
    system.start = cli::Start::kSlab;
    return system;
}

model::Topology slab_topology() { return model::make_uniform_topology(64, {16, 2, 4}); }

cli::Options slab_run(const std::filesystem::path& out, std::size_t steps, std::size_t threads) {
    cli::Options options;
    options.command = cli::Command::kRun;
    options.system = slab_system();
    options.steps = steps;
    options.thermo_every = 50;
    options.traj_every = 50;
    options.checkpoint_every = 100;
    options.threads = threads;
    options.out_dir = out.string();
    options.quiet = true;
    return options;
}

// Payloads of the records of the given kinds, in order.
std::vector<io::Bytes> payloads_of(const std::filesystem::path& path, std::initializer_list<io::RecordKind> kinds) {
    io::RecordReader reader(path);
    std::vector<io::Bytes> payloads;
    while (std::optional<io::Record> record = reader.next()) {
        if (std::find(kinds.begin(), kinds.end(), record->kind) != kinds.end()) {
            payloads.push_back(std::move(record->payload));
        }
    }
    CHECK(reader.stop_reason().empty());
    return payloads;
}

constexpr double kQuantum = 1e-3;

io::Frame synthetic_frame(const model::Topology& topology, double lx, double ly, double lz) {
    io::Frame frame;
    frame.box = {lx, ly, lz, 0.0, 0.0, 0.0};
    frame.quantum = kQuantum;
    frame.grid.assign(3 * topology.bead_count(), 0);
    return frame;
}

void place(io::Frame& frame, std::size_t bead, double x, double y, double z) {
    const std::size_t beads = frame.beads();
    frame.grid[bead] = static_cast<std::int32_t>(std::llround(x / kQuantum));
    frame.grid[beads + bead] = static_cast<std::int32_t>(std::llround(y / kQuantum));
    frame.grid[2 * beads + bead] = static_cast<std::int32_t>(std::llround(z / kQuantum));
}

// The numbers of a CSV file, one vector per row after the header ("nan" reads as NaN).
std::vector<std::vector<double>> read_csv(const std::filesystem::path& path) {
    std::ifstream in(path);
    std::vector<std::vector<double>> rows;
    std::string line;
    std::getline(in, line);
    while (std::getline(in, line)) {
        std::vector<double> row;
        for (std::size_t start = 0;;) {
            const std::size_t comma = line.find(',', start);
            row.push_back(std::stod(line.substr(start, comma == std::string::npos ? std::string::npos : comma - start)));
            if (comma == std::string::npos) {
                break;
            }
            start = comma + 1;
        }
        rows.push_back(std::move(row));
    }
    return rows;
}

// One bead per entry of `z`, all at x = y = 0, on a single chain.
io::Frame frame_of_heights(const model::Topology& topology, const std::vector<double>& z, double lx, double ly,
                           double lz) {
    io::Frame frame = synthetic_frame(topology, lx, ly, lz);
    for (std::size_t i = 0; i < z.size(); ++i) {
        place(frame, i, 0.0, 0.0, z[i]);
    }
    return frame;
}

// Heights whose count over every interval follows area * rho(z) to within one bead: error diffusion over
// steps of 0.01 along [-lz / 2, lz / 2).
template <class Density>
std::vector<double> heights_for(Density rho, double area, double lz) {
    std::vector<double> heights;
    constexpr double kStep = 0.01;
    double carry = 0.0;
    const auto steps = static_cast<std::size_t>(std::llround(lz / kStep));
    for (std::size_t k = 0; k < steps; ++k) {
        const double z = -0.5 * lz + (static_cast<double>(k) + 0.5) * kStep;
        carry += rho(z) * area * kStep;
        while (carry >= 1.0) {
            heights.push_back(z);
            carry -= 1.0;
        }
    }
    return heights;
}

}  // namespace

MNEMO_TEST(slab_start_fills_a_centred_block_with_short_bonds) {
    const model::Topology topology = slab_topology();
    const cli::SystemOptions system = slab_system();
    const core::Box box = app::run_box(topology.bead_count(), system);
    CHECK_NEAR(box.lx, std::cbrt(1024.0 / 0.75), 1e-12);
    CHECK(box.ly == box.lx);
    CHECK_NEAR(box.lz, 3.0 * box.lx, 1e-12);
    CHECK_NEAR(1024.0 / box.volume(), 0.25, 1e-12);

    const double jitter = 0.05;
    const core::State state = model::make_slab_state(topology, box, 0.85, jitter, 3);
    CHECK(state.box == box);
    CHECK(std::llround(box.lx / std::cbrt(1.0 / 0.85)) == 11);
    const double across = box.lx / 11.0;
    const double between = 1.0 / (0.85 * across * across);
    const double bottom = 0.5 * (box.lz - 9.0 * between);

    // Every bead sits within the jitter of its site: inside the cross-section, and in one of 9 layers centred
    // on lz / 2, 8 of them full.
    std::vector<std::size_t> per_layer(9, 0);
    double worst_offset = 0.0;
    bool inside = true;
    for (std::size_t i = 0; i < state.size(); ++i) {
        inside = inside && state.x[i] > 0.0 && state.x[i] < box.lx && state.y[i] > 0.0 && state.y[i] < box.ly;
        const double layer_floor = std::floor((state.z[i] - bottom) / between);
        CHECK(layer_floor >= 0.0 && layer_floor < 9.0);
        const auto layer = static_cast<std::size_t>(layer_floor);
        ++per_layer[layer];
        const double site = bottom + (static_cast<double>(layer) + 0.5) * between;
        worst_offset = test::worst_of(worst_offset, std::abs(state.z[i] - site));
    }
    CHECK(inside);
    CHECK(worst_offset <= jitter);
    CHECK((per_layer == std::vector<std::size_t>{121, 121, 121, 121, 121, 121, 121, 121, 56}));
    CHECK_NEAR(968.0 / (box.lx * box.ly * 8.0 * between), 0.85, 1e-12);  // the full layers
    const auto [low, high] = std::minmax_element(state.z.begin(), state.z.end());
    CHECK_NEAR(0.5 * (*low + *high), 0.5 * box.lz, jitter);

    // Bonds are one spacing (across or between layers) up to the jitter, and no two beads come closer than
    // the smallest spacing less the jitter, also through the periodic cross-section.
    const double worst_shift = 2.0 * std::sqrt(3.0) * jitter;
    double worst_bond = 0.0;
    for (std::size_t chain = 0; chain < topology.chain_count; ++chain) {
        for (std::size_t i = topology.chain_begin[chain]; i + 1 < topology.chain_begin[chain + 1]; ++i) {
            const double dx = state.x[i + 1] - state.x[i];
            const double dy = state.y[i + 1] - state.y[i];
            const double dz = state.z[i + 1] - state.z[i];
            const double length = std::sqrt(dx * dx + dy * dy + dz * dz);
            worst_bond = test::worst_of(worst_bond,
                                        std::min(std::abs(length - across), std::abs(length - between)));
        }
    }
    double closest = 1e300;
    for (std::size_t a = 0; a < state.size(); ++a) {
        for (std::size_t b = a + 1; b < state.size(); ++b) {
            const double dx = core::minimum_image(state.x[a] - state.x[b], box.lx, box.inv_lx);
            const double dy = core::minimum_image(state.y[a] - state.y[b], box.ly, box.inv_ly);
            const double dz = core::minimum_image(state.z[a] - state.z[b], box.lz, box.inv_lz);
            closest = std::min(closest, std::sqrt(dx * dx + dy * dy + dz * dz));
        }
    }
    test::note(std::format("box {:.4f} x {:.4f} x {:.4f}; spacings {:.4f} and {:.4f}; bond error {:.3f}, closest {:.4f}",
                           box.lx, box.ly, box.lz, across, between, worst_bond, closest));
    CHECK(worst_bond <= worst_shift);
    CHECK(closest >= std::min(across, between) - worst_shift);

    CHECK(state.x == model::make_slab_state(topology, box, 0.85, jitter, 3).x);
    CHECK(state.x != model::make_slab_state(topology, box, 0.85, jitter, 4).x);
}

MNEMO_TEST(slab_start_refuses_a_block_thicker_than_the_box) {
    const model::Topology topology = slab_topology();
    cli::SystemOptions system = slab_system();
    const core::Box box = app::run_box(topology.bead_count(), system);
    CHECK_THROWS((void)model::make_slab_state(topology, box, 0.2, 0.05, 1), std::invalid_argument);
    CHECK_THROWS((void)model::make_slab_state(topology, box, 0.85, 0.3, 1), std::invalid_argument);
    // A block at the density of a cube of n^3 beads fills it exactly: it is the lattice start, up to rounding.
    const model::Topology melt = model::make_uniform_topology(128, {32, 4, 4});
    const core::State full = model::make_slab_state(melt, app::run_box(4096, cli::SystemOptions{}), 0.85, 0.0, 1);
    const core::State lattice = model::make_lattice_state(melt, 0.85, 0.0, 1);
    double worst = 0.0;
    for (std::size_t i = 0; i < full.size(); ++i) {
        worst = test::worst_of(worst, std::abs(full.x[i] - lattice.x[i]));
        worst = test::worst_of(worst, std::abs(full.y[i] - lattice.y[i]));
        worst = test::worst_of(worst, std::abs(full.z[i] - lattice.z[i]));
    }
    CHECK(worst < 1e-12);
    // The lattice and gas starts fill a cube only.
    for (const cli::Start start : {cli::Start::kLattice, cli::Start::kGas}) {
        system.start = start;
        CHECK_THROWS((void)app::start_state(topology, system, 1), std::invalid_argument);
    }
}

MNEMO_TEST(run_box_check_takes_the_lattice_box_and_refuses_another) {
    // The lattice start's edge n cbrt(1 / density) is cbrt(N / density) up to rounding.
    cli::SystemOptions cubic;
    const model::Topology topology = model::make_uniform_topology(16, {32, 4, 4});
    const core::State lattice = model::make_lattice_state(topology, cubic.density, 0.05, 1);
    app::require_run_box(lattice.box, 512, cubic, "lattice");
    const cli::SystemOptions slab = slab_system();
    const core::Box box = app::run_box(1024, slab);
    app::require_run_box(box, 1024, slab, "slab");
    CHECK_THROWS(app::require_run_box(core::Box::orthorhombic(box.lx, box.ly, 1.001 * box.lz), 1024, slab, "longer"),
                 std::runtime_error);
    CHECK_THROWS(app::require_run_box(box, 1024, cubic, "cubic options"), std::runtime_error);
}

MNEMO_TEST(slab_options_round_trip_and_a_cube_writes_no_ratio) {
    cli::Options options;
    options.command = cli::Command::kRun;
    options.system = slab_system();
    options.system.slab_density = 0.7123456789012345;
    cli::Options again;
    cli::apply_arg_text(cli::format_arg_file(options), "slab.in", again);
    CHECK(again.system.start == cli::Start::kSlab);
    CHECK(again.system.box_ratio == 3.0);
    CHECK(again.system.slab_density == options.system.slab_density);
    CHECK(cli::format_arg_file(options).find("-box-ratio=3\n") != std::string::npos);
    // A cubic run's arg.in reads as before the option, so -continue still takes runs started before it.
    CHECK(cli::format_arg_file(cli::Options{}).find("-box-ratio") == std::string::npos);
    options.system.box_ratio = 0.0;
    CHECK_THROWS(cli::validate(options), std::invalid_argument);
}

MNEMO_TEST(slab_run_continues_bit_for_bit_and_from_needs_its_box) {
    // 200 steps straight against 100 steps and a continuation on another thread count, which names other
    // start options (only the checkpoint matters then); frames and the final state must match bit for bit.
    const test::TempDir dir("slab_restart");
    const std::filesystem::path straight = dir.path() / "straight";
    const std::filesystem::path pieces = dir.path() / "pieces";
    CHECK(app::run_md(slab_run(straight, 200, 1)) == 0);
    CHECK(app::run_md(slab_run(pieces, 100, 1)) == 0);
    cli::Options more = slab_run(pieces, 200, 3);
    more.continue_run = true;
    more.system.slab_density = 0.9;
    more.system.jitter = 0.01;
    CHECK(app::run_md(more) == 0);
    const auto frames = [](const std::filesystem::path& run) {
        return payloads_of(run / "traj.mnm", {io::RecordKind::kFrame});
    };
    const auto final_state = [](const std::filesystem::path& run) {
        return payloads_of(run / io::kCheckpointName,
                           {io::RecordKind::kState, io::RecordKind::kStickers, io::RecordKind::kTotals});
    };
    CHECK(frames(straight).size() == 5);
    CHECK(frames(straight) == frames(pieces));
    CHECK(final_state(straight) == final_state(pieces));

    // A continuation in another box is refused.
    cli::Options other_box = slab_run(pieces, 300, 1);
    other_box.continue_run = true;
    other_box.system.box_ratio = 2.0;
    CHECK_THROWS(app::run_md(other_box), std::runtime_error);

    // -from takes the slab's checkpoint with the same density and ratio, and refuses another box.
    const std::string checkpoint = (straight / io::kCheckpointName).string();
    cli::Options child = slab_run(dir.path() / "child", 50, 1);
    child.from = checkpoint;
    CHECK(app::run_md(child) == 0);
    CHECK(io::read_checkpoint(dir.path() / "child" / io::kCheckpointName).step == 250);
    cli::Options longer = slab_run(dir.path() / "longer", 50, 1);
    longer.from = checkpoint;
    longer.system.box_ratio = 2.0;
    CHECK_THROWS(app::run_md(longer), std::runtime_error);
    cli::Options denser = slab_run(dir.path() / "denser", 50, 1);
    denser.from = checkpoint;
    denser.system.density = 0.3;
    CHECK_THROWS(app::run_md(denser), std::runtime_error);
}

MNEMO_TEST(circular_centre_finds_a_slab_across_the_periodic_boundary) {
    // In a box of lz = 30: 60 beads evenly over [27.05, 32.95], a slab across z = 30 = 0, some of them moved by
    // whole box edges as unwrapped positions are, and 120 beads on an even grid over the box, which add nothing
    // to the circular mean. A plain mean of the wrapped heights would put the centre near 15.
    const model::Topology topology = model::make_uniform_topology(45, {4, 0, 4});
    io::Frame frame = synthetic_frame(topology, 10.0, 10.0, 30.0);
    for (std::size_t i = 0; i < 60; ++i) {
        const double image = 30.0 * (static_cast<double>(i % 3) - 1.0);
        place(frame, i, 1.0, 1.0, 27.05 + 0.1 * static_cast<double>(i) + image);
    }
    for (std::size_t i = 0; i < 120; ++i) {
        place(frame, 60 + i, 2.0, 2.0, 0.25 * static_cast<double>(i));
    }
    const analysis::SlabCentre centre = analysis::circular_centre(frame);
    test::note(std::format("centre {:.3e}, resultant {:.6f}", centre.z, centre.resultant));
    CHECK(std::min(centre.z, 30.0 - centre.z) < 1e-9);
    // The slab alone has sin(pi w / lz) / (pi w / lz) at w = 6, diluted by the 120 beads around it.
    const double slab = std::sin(0.2 * std::numbers::pi) / (0.2 * std::numbers::pi);
    CHECK_NEAR(centre.resultant, slab * 60.0 / 180.0, 1e-4);
}

MNEMO_TEST(density_profile_of_a_synthetic_slab_has_its_densities) {
    // A box of 4 x 4 x 24. In heights shifted so that the slab centre is at 12: 16 planes of 4 beads every 0.5
    // from 8.25 to 15.75 (density 0.5 over [8, 16)), and planes of one bead at 1, 3, 5, 7, 17, 19, 21 and 23
    // (density 1/32 elsewhere). The frame holds them with the slab centred on z = 1, across the periodic
    // boundary, and some moved by whole box edges. Stickers are beads 4 + 8 c; motifs 3 (bead 28, at 11.75)
    // and 8 (bead 68, at 17) are O.
    const model::Topology topology = model::make_uniform_topology(9, {8, 1, 4});
    io::Frame frame = synthetic_frame(topology, 4.0, 4.0, 24.0);
    const auto put = [&frame](std::size_t bead, double x, double y, double shifted) {
        const double image = 24.0 * (static_cast<double>(bead % 3) - 1.0);
        place(frame, bead, x, y, shifted - 11.0 + image);
    };
    for (std::size_t i = 0; i < 64; ++i) {
        put(i, 1.0 + 2.0 * static_cast<double>(i % 2), 1.0 + 2.0 * static_cast<double>((i / 2) % 2),
            8.25 + 0.5 * static_cast<double>(i / 4));
    }
    const std::vector<double> dilute_planes{1.0, 3.0, 5.0, 7.0, 17.0, 19.0, 21.0, 23.0};
    for (std::size_t i = 0; i < dilute_planes.size(); ++i) {
        put(64 + i, 2.0, 2.0, dilute_planes[i]);
    }
    frame.has_graph = true;
    frame.graph = io::GraphSnapshot{{0, 0, 0, 1, 0, 0, 0, 0, 1}, {}};

    // Bins of 2 sigma; windows of lz / 6 = 4 sigma: the 8 planes within 2 of the centre, and the planes at 1
    // and 23.
    analysis::DensityProfile profile(topology, {2.0, 0.0, 0.0});
    const analysis::PhaseRow row = profile.add(frame, true);
    CHECK_NEAR(row.centre.z, 1.0, 1e-9);
    CHECK_NEAR(row.dense.beads, 0.5, 1e-12);
    CHECK_NEAR(row.dilute.beads, 1.0 / 32.0, 1e-12);
    CHECK_NEAR(row.dense.stickers, 4.0 / 64.0, 1e-12);  // beads 20, 28, 36 and 44
    CHECK_NEAR(row.dense.o_stickers, 1.0 / 64.0, 1e-12);
    CHECK(row.dilute.stickers == 0.0 && row.dilute.o_stickers == 0.0);
    CHECK_NEAR(row.thickness, 8.0, 1e-9);  // a sharp slab is its own equimolar slab
    const std::vector<analysis::ProfileBin> bins = profile.averaged();
    CHECK(bins.size() == 12);
    CHECK_NEAR(bins.front().z, -11.0, 1e-12);
    double beads = 0.0;
    double stickers = 0.0;
    double ordered = 0.0;
    for (const analysis::ProfileBin& bin : bins) {
        CHECK_NEAR(bin.density.beads, std::abs(bin.z) < 4.0 ? 0.5 : 1.0 / 32.0, 1e-12);
        beads += bin.density.beads * 32.0;
        stickers += bin.density.stickers * 32.0;
        ordered += bin.density.o_stickers * 32.0;
    }
    CHECK_NEAR(beads, 72.0, 1e-9);
    CHECK_NEAR(stickers, 9.0, 1e-9);
    CHECK_NEAR(ordered, 2.0, 1e-9);
    // A sharp step has no interface bins to fit.
    CHECK(profile.fit().bins == 0 && std::isnan(profile.fit().width));

    // One box per profile, and windows that leave room for each other.
    io::Frame longer = frame;
    longer.box[2] = 25.0;
    CHECK_THROWS((void)profile.add(longer, true), std::invalid_argument);
    analysis::DensityProfile crowded(topology, {2.0, 20.0, 10.0});
    CHECK_THROWS((void)crowded.add(frame, true), std::invalid_argument);
}

MNEMO_TEST(tanh_fit_recovers_the_interface_of_a_smooth_slab) {
    // rho(z) = 0.02 + 0.39 (1 - tanh((|z| - 8) / 1.5)) over a 100 x 100 cross-section and lz = 40, to within
    // one bead per 0.01 sigma: 133 thousand beads. Windows of 6 sigma end between the heights' grid points;
    // their plateaus sit within 0.1 % of 0.8 and 0.02. Bins of 0.5 smooth the interface a little: the fit's
    // width comes out about 0.5 % wide.
    const auto rho = [](double z) { return 0.02 + 0.39 * (1.0 - std::tanh((std::abs(z) - 8.0) / 1.5)); };
    const std::vector<double> heights = heights_for(rho, 1e4, 40.0);
    const model::Topology topology = model::make_uniform_topology(1, {heights.size(), 0, 4});
    analysis::DensityProfile profile(topology, {0.5, 6.0, 6.0});
    const analysis::PhaseRow row = profile.add(frame_of_heights(topology, heights, 100.0, 100.0, 40.0), true);
    const analysis::InterfaceFit fit = profile.fit();
    test::note(std::format("{} beads: dense {:.5f}, dilute {:.5f}, equimolar thickness {:.4f}; fit from {} bins: "
                           "position {:.4f}, width {:.4f}",
                           heights.size(), row.dense.beads, row.dilute.beads, row.thickness, fit.bins, fit.position,
                           fit.width));
    CHECK_NEAR(row.dense.beads, 0.8, 0.002);
    CHECK_NEAR(row.dilute.beads, 0.02, 1e-4);
    CHECK_NEAR(row.thickness, 16.0, 0.02);
    CHECK(fit.bins >= 10);
    CHECK_NEAR(fit.position, 8.0, 0.02);
    CHECK_NEAR(fit.width, 1.5, 0.02);

    // A box filled evenly has no slab: no thickness, no fit.
    const std::vector<double> even = heights_for([](double) { return 0.5; }, 100.0, 40.0);
    const model::Topology filled = model::make_uniform_topology(1, {even.size(), 0, 4});
    analysis::DensityProfile flat(filled, {0.5, 0.0, 0.0});
    CHECK(std::isnan(flat.add(frame_of_heights(filled, even, 10.0, 10.0, 40.0), true).thickness));
    CHECK(std::isnan(flat.fit().position));

    // The slab start of the pilot system, a cubic block at 0.85 in the middle third of the box. Its windows
    // hold whole layers, so dense is 0.85 and the equimolar thickness the block's edge. Bins of 0.5 sigma across
    // layers 1.06 sigma apart alternate between full and nearly empty; the few that pass as interface give a
    // midpoint far from the equimolar surface, and the fit is dropped.
    const model::Topology melt = model::make_uniform_topology(128, {32, 4, 4});
    cli::SystemOptions system = slab_system();
    system.density = 0.85 / 3.0;
    const core::Box box = app::run_box(4096, system);
    const core::State start = model::make_slab_state(melt, box, 0.85, 0.05, 1);
    io::Frame layers = synthetic_frame(melt, box.lx, box.ly, box.lz);
    for (std::size_t i = 0; i < start.size(); ++i) {
        place(layers, i, start.x[i], start.y[i], start.z[i]);
    }
    analysis::DensityProfile lattice(melt, {0.5, 0.0, 0.0});
    const analysis::PhaseRow first = lattice.add(layers, true);
    const analysis::InterfaceFit refused = lattice.fit();
    test::note(std::format("slab start: dense {:.6f}, dilute {}, thickness {:.6f} (edge {:.6f}); {} bins pass as "
                           "interface, fit dropped: {}",
                           first.dense.beads, first.dilute.beads, first.thickness, box.lx, refused.bins,
                           std::isnan(refused.position)));
    CHECK_NEAR(first.dense.beads, 0.85, 1e-9);
    CHECK(first.dilute.beads == 0.0);
    CHECK_NEAR(first.thickness, box.lx, 1e-9);
    CHECK(refused.bins >= 3 && std::isnan(refused.position) && std::isnan(refused.width));
}

MNEMO_TEST(slab_run_through_analyze_gives_a_profile_of_every_bead) {
    // 200 steps of the slab run with a frame every 50 steps; the profile averaged over frames 1-4.
    const test::TempDir dir("slab_analyze");
    const cli::Options run = slab_run(dir.path() / "run", 200, 1);
    CHECK(app::run_md(run) == 0);
    cli::Options analyze;
    analyze.command = cli::Command::kAnalyze;
    analyze.analyze_dir = run.out_dir;
    analyze.out_dir = (dir.path() / "analysis").string();
    analyze.frames = "1:";
    analyze.quiet = true;
    CHECK(app::run_analyze(analyze) == 0);

    const std::vector<std::vector<double>> profile = read_csv(dir.path() / "analysis" / "density_profile.csv");
    const std::vector<std::vector<double>> phases = read_csv(dir.path() / "analysis" / "phase_densities.csv");
    const core::Box box = app::run_box(1024, slab_system());
    CHECK(profile.size() == 67);  // round(33.28 / 0.5)
    const double slice = box.lx * box.ly * box.lz / static_cast<double>(profile.size());
    double beads = 0.0;
    double stickers = 0.0;
    for (const std::vector<double>& bin : profile) {
        CHECK(bin.size() == 5);
        beads += bin[1] * slice;
        stickers += bin[2] * slice;
    }
    CHECK_NEAR(profile.front()[0], -0.5 * box.lz + 0.5 * box.lz / 67.0, 1e-8);
    test::note(std::format("profile holds {:.8f} beads and {:.8f} stickers; step 0: dense {:.4f}, dilute {:.4f}, "
                           "step 200: dense {:.4f}, dilute {:.4f}",
                           beads, stickers, phases[0][4], phases[0][5], phases[4][4], phases[4][5]));
    CHECK_NEAR(beads, 1024.0, 1e-6);
    CHECK_NEAR(stickers, 128.0, 1e-6);
    CHECK(phases.size() == 5);
    for (std::size_t k = 0; k < phases.size(); ++k) {
        CHECK(phases[k][0] == 50.0 * static_cast<double>(k));
    }
    CHECK(phases[0][5] == 0.0);  // at step 0 the block is all there is
    CHECK(phases[0][4] > 0.6 && phases[0][4] < 1.0);
}

MNEMO_TEST(drop_start_is_a_ball_of_chain_cells_with_short_bonds) {
    // 256 chains of 32 beads at 0.72 in a cubic box at 0.05: sites 1.1157 apart, one chain in every cell of
    // 4 x 4 x 2 sites, the 256 cells nearest to the centre of a box of edge 54.72. A ball of that volume has a
    // radius of 13.95.
    const model::Topology topology = model::make_uniform_topology(256, {32, 4, 4});
    cli::SystemOptions system;
    system.chains = 256;
    system.density = 0.05;
    system.slab_density = 0.72;
    system.start = cli::Start::kDrop;
    const core::Box box = app::run_box(topology.bead_count(), system);
    CHECK_NEAR(box.lx, std::cbrt(8192.0 / 0.05), 1e-12);
    CHECK(box.ly == box.lx && box.lz == box.lx);
    const double spacing = std::cbrt(1.0 / 0.72);
    const double radius = std::cbrt(0.75 * 8192.0 / (0.72 * std::numbers::pi));
    const double diagonal = 6.0 * spacing;  // of a cell: sqrt(16 + 16 + 4) sites
    const double jitter = 0.05;
    const double worst_shift = 2.0 * std::sqrt(3.0) * jitter;

    const core::State state = model::make_drop_state(topology, box, 0.72, jitter, 3);
    CHECK(state.box == box);
    CHECK(state.size() == 8192);
    // Every chain lies in one cell, with bonds of one spacing up to the jitter.
    double worst_bond = 0.0;
    bool in_cells = true;
    for (std::size_t chain = 0; chain < topology.chain_count; ++chain) {
        const std::size_t first = topology.chain_begin[chain];
        const std::size_t last = topology.chain_begin[chain + 1];
        const auto [x_low, x_high] = std::minmax_element(state.x.begin() + first, state.x.begin() + last);
        const auto [y_low, y_high] = std::minmax_element(state.y.begin() + first, state.y.begin() + last);
        const auto [z_low, z_high] = std::minmax_element(state.z.begin() + first, state.z.begin() + last);
        in_cells = in_cells && *x_high - *x_low <= 3.0 * spacing + 2.0 * jitter &&
                   *y_high - *y_low <= 3.0 * spacing + 2.0 * jitter && *z_high - *z_low <= spacing + 2.0 * jitter;
        for (std::size_t i = first; i + 1 < last; ++i) {
            const double dx = state.x[i + 1] - state.x[i];
            const double dy = state.y[i + 1] - state.y[i];
            const double dz = state.z[i + 1] - state.z[i];
            worst_bond = test::worst_of(worst_bond, std::abs(std::sqrt(dx * dx + dy * dy + dz * dz) - spacing));
        }
    }
    CHECK(in_cells);
    CHECK(worst_bond <= worst_shift);
    // No two beads come closer than a spacing less the jitter; the ball is far from its periodic images.
    double closest = 1e300;
    for (std::size_t a = 0; a < state.size(); ++a) {
        for (std::size_t b = a + 1; b < state.size(); ++b) {
            const double dx = core::minimum_image(state.x[a] - state.x[b], box.lx, box.inv_lx);
            const double dy = core::minimum_image(state.y[a] - state.y[b], box.ly, box.inv_ly);
            const double dz = core::minimum_image(state.z[a] - state.z[b], box.lz, box.inv_lz);
            closest = std::min(closest, dx * dx + dy * dy + dz * dz);
        }
    }
    closest = std::sqrt(closest);
    CHECK(closest >= spacing - worst_shift);

    // A ball round the centre of the box: no bead farther than the radius and half a cell's diagonal, no site
    // empty within the radius less that, the centre of mass near the centre, the principal moments alike.
    const core::State sites = model::make_drop_state(topology, box, 0.72, 0.0, 3);
    const double inner = radius - 0.5 * diagonal - spacing;
    std::size_t within = 0;
    double farthest = 0.0;
    std::array<double, 3> mean{};
    for (std::size_t i = 0; i < sites.size(); ++i) {
        const std::array<double, 3> d{sites.x[i] - 0.5 * box.lx, sites.y[i] - 0.5 * box.ly, sites.z[i] - 0.5 * box.lz};
        const double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        farthest = std::max(farthest, r);
        within += r < inner ? 1 : 0;
        for (std::size_t axis = 0; axis < 3; ++axis) {
            mean[axis] += d[axis] / static_cast<double>(sites.size());
        }
    }
    std::size_t lattice_sites = 0;
    const int reach = static_cast<int>(std::ceil(inner / spacing)) + 1;
    for (int ix = -reach; ix < reach; ++ix) {
        for (int iy = -reach; iy < reach; ++iy) {
            for (int iz = -reach; iz < reach; ++iz) {
                const double x = (ix + 0.5) * spacing;
                const double y = (iy + 0.5) * spacing;
                const double z = (iz + 0.5) * spacing;
                lattice_sites += std::sqrt(x * x + y * y + z * z) < inner ? 1 : 0;
            }
        }
    }
    std::array<double, 3> moment{};
    for (std::size_t i = 0; i < sites.size(); ++i) {
        const std::array<double, 3> d{sites.x[i] - 0.5 * box.lx - mean[0], sites.y[i] - 0.5 * box.ly - mean[1],
                                      sites.z[i] - 0.5 * box.lz - mean[2]};
        for (std::size_t axis = 0; axis < 3; ++axis) {
            moment[axis] += d[axis] * d[axis] / static_cast<double>(sites.size());
        }
    }
    const double offset = std::sqrt(mean[0] * mean[0] + mean[1] * mean[1] + mean[2] * mean[2]);
    const auto [least, most] = std::minmax_element(moment.begin(), moment.end());
    test::note(std::format("box {:.3f}; radius {:.3f}, farthest site {:.3f}; {} sites within {:.3f} ({} of the lattice); "
                           "centre of mass {:.3f} off; <x^2>, <y^2>, <z^2> = {:.2f}, {:.2f}, {:.2f} (R^2 / 5 = {:.2f}); "
                           "bond error {:.3f}, closest {:.4f}",
                           box.lx, radius, farthest, within, inner, lattice_sites, offset, moment[0], moment[1],
                           moment[2], radius * radius / 5.0, worst_bond, closest));
    CHECK(farthest <= radius + 0.5 * diagonal);
    CHECK(within == lattice_sites && within > 2000);
    CHECK(offset < 1.0);
    CHECK(*most / *least < 1.35);
    CHECK(std::abs((moment[0] + moment[1] + moment[2]) / (0.6 * radius * radius) - 1.0) < 0.06);
    CHECK(radius + 12.0 < 0.5 * box.lx);  // at least 24 sigma between the surfaces of the ball and of its nearest image

    // The same seed gives the same ball; another seed takes other cells of the last shell and other offsets.
    CHECK(state.x == model::make_drop_state(topology, box, 0.72, jitter, 3).x);
    CHECK(state.x != model::make_drop_state(topology, box, 0.72, jitter, 4).x);
    CHECK(sites.x != model::make_drop_state(topology, box, 0.72, 0.0, 4).x);
    // The start of a run is this state.
    system.jitter = jitter;
    CHECK(app::start_state(topology, system, 3).x == state.x);
    CHECK(app::start_state(topology, system, 3).z == state.z);
}

MNEMO_TEST(drop_start_refuses_what_does_not_fit_and_its_options_round_trip) {
    const model::Topology topology = slab_topology();  // 64 chains of 16 beads: cells of 3 x 3 x 2 sites
    cli::SystemOptions system = slab_system();
    system.density = 0.05;
    system.box_ratio = 1.0;
    system.start = cli::Start::kDrop;
    const core::Box box = app::run_box(topology.bead_count(), system);
    const core::State state = model::make_drop_state(topology, box, 0.85, 0.05, 1);
    const double spacing = std::cbrt(16.0 / (18.0 * 0.85));
    double worst_bond = 0.0;
    for (std::size_t chain = 0; chain < topology.chain_count; ++chain) {
        for (std::size_t i = topology.chain_begin[chain]; i + 1 < topology.chain_begin[chain + 1]; ++i) {
            const double dx = state.x[i + 1] - state.x[i];
            const double dy = state.y[i + 1] - state.y[i];
            const double dz = state.z[i + 1] - state.z[i];
            worst_bond = test::worst_of(worst_bond, std::abs(std::sqrt(dx * dx + dy * dy + dz * dz) - spacing));
        }
    }
    CHECK(worst_bond <= 2.0 * std::sqrt(3.0) * 0.05);
    CHECK_THROWS((void)model::make_drop_state(topology, box, 0.04, 0.05, 1), std::invalid_argument);  // too wide
    CHECK_THROWS((void)model::make_drop_state(topology, box, 0.85, 0.3, 1), std::invalid_argument);   // jitter
    system.box_ratio = 3.0;
    CHECK_THROWS((void)app::start_state(topology, system, 1), std::invalid_argument);  // a drop needs a cube
    system.box_ratio = 1.0;

    cli::Options options;
    options.command = cli::Command::kRun;
    options.system = system;
    options.integrator.zone_gamma = 30.0;
    options.integrator.zone_half = 12.25;
    options.integrator.zone_sphere = true;
    const std::string text = cli::format_arg_file(options);
    CHECK(text.find("-start=drop\n") != std::string::npos);
    CHECK(text.find("-zone-shape=sphere\n") != std::string::npos);
    cli::Options again;
    cli::apply_arg_text(text, "drop.in", again);
    CHECK(again.system.start == cli::Start::kDrop);
    CHECK(again.integrator.zone_sphere);
    CHECK(again.integrator.zone_half == 12.25);
    // A slab's zone, and a run without zone friction, write no shape: their arg.in reads as before the option.
    options.integrator.zone_sphere = false;
    CHECK(cli::format_arg_file(options).find("-zone-shape") == std::string::npos);
    options.integrator.zone_sphere = true;
    options.integrator.zone_gamma = 0.0;
    CHECK(cli::format_arg_file(options).find("-zone-shape") == std::string::npos);
    cli::Options bad;
    CHECK_THROWS(cli::apply_arg_text("-zone-shape=cube\n", "bad.in", bad), std::invalid_argument);
    CHECK_THROWS(cli::apply_arg_text("-start=ball\n", "bad.in", bad), std::invalid_argument);
}

}  // namespace mnemo

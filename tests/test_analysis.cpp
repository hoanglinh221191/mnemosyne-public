#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <numbers>
#include <string>
#include <vector>

#include "analysis/bonds.hpp"
#include "analysis/density_profile.hpp"
#include "analysis/msd.hpp"
#include "analysis/network.hpp"
#include "analysis/order.hpp"
#include "analysis/overlap.hpp"
#include "app/commands.hpp"
#include "cli/options.hpp"
#include "exec/executor.hpp"
#include "io/bytes.hpp"
#include "io/frame_codec.hpp"
#include "model/topology.hpp"
#include "rng/pcg32.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"

namespace mnemo {
namespace {

using test::empty_frame;
using test::place;
using test::place_motif;

}  // namespace

MNEMO_TEST(largest_eigenvalue_and_isotropic_baseline) {
    CHECK_NEAR(analysis::largest_eigenvalue({3.0, 1.0, 2.0, 0.0, 0.0, 0.0}), 3.0, 1e-14);
    CHECK_NEAR(analysis::largest_eigenvalue({0.5, 0.5, 0.5, 0.0, 0.0, 0.0}), 0.5, 1e-14);
    // R diag(5, 1, -2) R^T with R a rotation by 0.7 about z, then 0.4 about x.
    const double c1 = std::cos(0.7);
    const double s1 = std::sin(0.7);
    const double c2 = std::cos(0.4);
    const double s2 = std::sin(0.4);
    const std::array<std::array<double, 3>, 3> r{{{c1, -s1 * c2, s1 * s2}, {s1, c1 * c2, -c1 * s2}, {0.0, s2, c2}}};
    const std::array<double, 3> d{5.0, 1.0, -2.0};
    const auto element = [&](std::size_t i, std::size_t j) {
        double sum = 0.0;
        for (std::size_t k = 0; k < 3; ++k) {
            sum += r[i][k] * d[k] * r[j][k];
        }
        return sum;
    };
    CHECK_NEAR(analysis::largest_eigenvalue({element(0, 0), element(1, 1), element(2, 2), element(0, 1), element(0, 2),
                                             element(1, 2)}),
               5.0, 1e-12);
    analysis::IsotropicBaseline baseline;
    CHECK_NEAR(baseline(1), 2.0 / 3.0, 1e-12);  // one direction is perfectly ordered
    test::note(std::format("isotropic baseline: n=2 {:.3f}, n=10 {:.3f}, n=100 {:.3f}", baseline(2), baseline(10),
                           baseline(100)));
    CHECK(baseline(2) < baseline(1) && baseline(10) < baseline(2) && baseline(100) < baseline(10));
    CHECK(baseline(100) > 0.02 && baseline(100) < 0.2);
}

MNEMO_TEST(msd_takes_out_the_collective_drift) {
    // Two 4-bead chains: chain 0 moves +0.5 sigma along x per frame, chain 1 stays. The centre of mass moves
    // 0.25 per frame, so relative to it every bead and chain centre moves 0.25 k after k frames.
    const model::Topology topology = model::make_uniform_topology(2, {4, 0, 4});
    analysis::MsdFromOrigins msd(topology, {0, 1});
    for (std::uint64_t k = 0; k < 4; ++k) {
        io::Frame frame = empty_frame(topology, 100 * k);
        for (std::size_t i = 0; i < 8; ++i) {
            const double shift = i < 4 ? 0.5 * static_cast<double>(k) : 0.0;
            place(frame, i, static_cast<double>(i) + shift + 3.0, 1.0, 2.0);
        }
        msd.add(k, frame);
    }
    const auto& rows = msd.rows();
    CHECK(rows.size() == 3 + 2);  // origin 0 to frames 1-3, origin 1 to frames 2-3
    for (const auto& row : rows) {
        const double frames = static_cast<double>(row.step - row.origin_step) / 100.0;
        CHECK_NEAR(row.msd.beads, 0.0625 * frames * frames, 1e-12);
        CHECK_NEAR(row.msd.chains, 0.0625 * frames * frames, 1e-12);
    }
    const std::vector<analysis::LagRow> averaged = analysis::average_by_lag(rows);
    CHECK(averaged.size() == 3 && averaged[0].lag_steps == 100 && averaged[0].origins == 2);
    CHECK_NEAR(averaged[1].msd.beads, 0.25, 1e-12);
}

MNEMO_TEST(bond_survival_and_memory_follow_the_log) {
    // Motifs 0-3. At step 0 edge 0-1 exists (birth unknown); then 2-3 links at 10, 0-1 breaks at 20, 2-3 breaks
    // at 30 and links again at 40; the log ends at 100.
    using stickers::ReactionKind;
    analysis::BondAnalysis bonds(4, {5, 15}, {10, 30});
    bonds.graph(0, io::GraphSnapshot{{0, 0, 0, 0}, {{0, 1}}});
    bonds.event({10, 2, 3, ReactionKind::kLink});
    bonds.event({20, 0, 1, ReactionKind::kUnlink});
    bonds.event({30, 2, 3, ReactionKind::kUnlink});
    bonds.event({40, 2, 3, ReactionKind::kLink});
    bonds.finish(100);

    const auto& memory = bonds.memory();
    CHECK(memory.size() == 4);
    const auto row = [&memory](std::uint64_t age, std::uint64_t lag) {
        for (const auto& r : memory) {
            if (r.age == age && r.lag == lag) {
                return r;
            }
        }
        return analysis::BondAnalysis::MemoryRow{};
    };
    CHECK(row(5, 10).bonds == 1 && row(5, 10).continuous == 1.0 && row(5, 10).occupancy == 1.0);
    CHECK(row(5, 30).continuous == 0.0 && row(5, 30).occupancy == 0.0);
    CHECK(row(15, 10).bonds == 2 && row(15, 10).continuous == 0.5 && row(15, 10).occupancy == 0.5);
    CHECK(row(15, 30).continuous == 0.0 && row(15, 30).occupancy == 0.5);  // 2-3 bound again: rebinding counts

    const auto survival = bonds.survival();
    CHECK(survival.size() == 1 && survival[0].lifetime == 20 && survival[0].at_risk == 2 && survival[0].survival == 0.5);
    const analysis::BondAnalysis::Summary summary = bonds.summary();
    CHECK(summary.initial == 1 && summary.completed == 1 && summary.censored == 1);
    CHECK(summary.links == 2 && summary.unlinks == 2 && summary.mean_completed == 20.0);
    CHECK(summary.restricted_mean == 20.0);

    analysis::BondAnalysis broken(4, {}, {});
    broken.graph(0, io::GraphSnapshot{{0, 0, 0, 0}, {}});
    CHECK_THROWS(broken.event({3, 0, 1, ReactionKind::kUnlink}), io::FormatError);
    CHECK_THROWS(broken.graph(5, io::GraphSnapshot{{0, 0, 0, 0}, {{1, 2}}}), io::FormatError);
}

MNEMO_TEST(order_finds_ladders_rings_and_alignment) {
    // Five 6-bead chains, one motif each, directions along +z. Motifs 0-3 are O with stickers on a straight
    // line, 1 sigma apart, linked 0-1-2-3; motif 4 is D and linked to motif 0, blocking that end.
    const model::Topology topology = model::make_uniform_topology(5, {6, 1, 4});
    io::Frame frame = empty_frame(topology, 0);
    for (std::uint32_t m = 0; m < 4; ++m) {
        place_motif(frame, topology, m, 5.0 + static_cast<double>(m), 5.0);
    }
    place_motif(frame, topology, 4, 4.0, 8.0);
    frame.has_graph = true;
    frame.graph = io::GraphSnapshot{{1, 1, 1, 1, 0}, {{0, 1}, {0, 4}, {1, 2}, {2, 3}}};
    analysis::IsotropicBaseline baseline;
    analysis::LadderLengths lengths;
    const analysis::OrderRow row = analysis::order_of_frame(topology, frame, 1.5, baseline, &lengths);
    CHECK(row.o_motifs == 4 && row.oo_edges == 3 && row.singlets == 0 && row.ladders == 1 && row.rings == 0);
    CHECK(row.max_length == 4 && row.mean_length == 4.0 && row.chains_per_ladder == 4.0);
    CHECK_NEAR(row.straightness, 1.0, 1e-12);
    CHECK(row.blocked_ends == 1 && row.free_ends == 1);
    CHECK_NEAR(row.lambda_global, 2.0 / 3.0, 1e-12);
    CHECK_NEAR(row.lambda_local, 2.0 / 3.0, 1e-12);
    CHECK_NEAR(row.local_o_count, 2.5, 1e-12);  // neighbourhoods of 2, 3, 3 and 2 within 1.5 sigma
    CHECK_NEAR(row.lambda_all, 2.0 / 3.0, 1e-12);  // the D motif is parallel too
    CHECK(lengths.open.size() == 5 && lengths.open[4] == 1);

    // Bend the ladder by 90 degrees at motif 2, and close motifs 0-1-2 into a ring instead.
    place_motif(frame, topology, 3, 7.0, 6.0);
    CHECK_NEAR(analysis::order_of_frame(topology, frame, 1.5, baseline).straightness, 0.5, 1e-12);
    frame.graph = io::GraphSnapshot{{1, 1, 1, 0, 0}, {{0, 1}, {0, 2}, {1, 2}}};
    analysis::LadderLengths ring_lengths;
    const analysis::OrderRow ring = analysis::order_of_frame(topology, frame, 1.5, baseline, &ring_lengths);
    CHECK(ring.rings == 1 && ring.ladders == 0 && ring.singlets == 0 && ring_lengths.rings[3] == 1);
}

MNEMO_TEST(overlap_matches_a_direct_count_over_pairs) {
    // Three 5-bead chains scattered in a box of 6, so that many pairs meet through the boundary, with unwrapped
    // positions on both sides of it; then every coordinate moved by up to 1.5 and one in five by a whole box. The
    // overlap and the pair MSD must equal a direct count over the pairs that are not bonded neighbours, with
    // distances by the minimum image of the unwrapped positions; the dense columns, over the pairs of beads
    // 0-6, marked in the dense window of the origin frame.
    const model::Topology topology = model::make_uniform_topology(3, {5, 0, 5});
    const std::size_t beads = topology.bead_count();
    rng::Pcg32 random(11, 3);
    io::Frame start = empty_frame(topology, 0);
    io::Frame later = empty_frame(topology, 100);
    start.box = later.box = {6.0, 6.0, 6.0, 0.0, 0.0, 0.0};
    for (std::size_t i = 0; i < beads; ++i) {
        std::array<double, 3> a{};
        std::array<double, 3> b{};
        for (std::size_t axis = 0; axis < 3; ++axis) {
            a[axis] = 6.0 * random.next_unit() - 3.0;
            const double whole = random.next_unit() < 0.2 ? 6.0 : 0.0;
            b[axis] = a[axis] + 3.0 * (random.next_unit() - 0.5) + whole;
        }
        place(start, i, a[0], a[1], a[2]);
        place(later, i, b[0], b[1], b[2]);
    }
    std::vector<std::uint8_t> windows(beads, analysis::kOutsideWindows);
    for (std::size_t i = 0; i < 7; ++i) {
        windows[i] = analysis::kDenseWindow;
    }
    windows[9] = analysis::kDiluteWindow;

    const auto distance = [](const io::Frame& frame, std::size_t i, std::size_t j) {
        double sum = 0.0;
        for (std::size_t plane = 0; plane < 3; ++plane) {
            const double length = frame.box[plane];
            const double d = frame.position(plane, i) - frame.position(plane, j);
            const double image = d - length * std::nearbyint(d / length);
            sum += image * image;
        }
        return std::sqrt(sum);
    };
    std::uint64_t pairs = 0;
    std::uint64_t close = 0;
    std::uint64_t dense_pairs = 0;
    std::uint64_t dense_close = 0;
    double squares = 0.0;
    double dense_squares = 0.0;
    for (std::size_t i = 0; i < beads; ++i) {
        for (std::size_t j = i + 1; j < beads; ++j) {
            if (j == i + 1 && i % 5 != 4) {
                continue;  // bonded neighbours
            }
            const double change = distance(later, i, j) - distance(start, i, j);
            ++pairs;
            close += std::abs(change) < 1.0 ? 1 : 0;
            squares += change * change;
            if (i < 7 && j < 7) {
                ++dense_pairs;
                dense_close += std::abs(change) < 1.0 ? 1 : 0;
                dense_squares += change * change;
            }
        }
    }
    std::vector<analysis::OverlapFromAges::Row> by_threads;
    for (const std::size_t threads : {1U, 3U}) {
        exec::Executor executor(threads);
        analysis::OverlapFromAges overlap(topology, {0}, {1}, 1.0, executor);
        overlap.add(0, start, windows);
        overlap.add(1, later, {});
        CHECK(overlap.rows().size() == 1);
        by_threads.push_back(overlap.rows().front());
    }
    const analysis::OverlapFromAges::Row& row = by_threads[0];
    test::note(std::format("{} pairs, {} closer than 1 sigma to their old distance; dense {} and {}", pairs, close,
                           dense_pairs, dense_close));
    CHECK(pairs == 105 - 12 && dense_pairs == 21 - 5);
    CHECK(close > 10 && close + 10 < pairs);  // the threshold is in play
    CHECK(row.pairs == pairs);
    CHECK(row.overlap == static_cast<double>(close) / static_cast<double>(pairs));
    CHECK_NEAR(row.pair_msd, squares / static_cast<double>(pairs), 1e-12);
    CHECK(row.dense_pairs == dense_pairs);
    CHECK(row.dense_overlap == static_cast<double>(dense_close) / static_cast<double>(dense_pairs));
    CHECK_NEAR(row.dense_pair_msd, dense_squares / static_cast<double>(dense_pairs), 1e-12);
    const analysis::OverlapFromAges::Row& three = by_threads[1];
    CHECK(three.pairs == row.pairs && three.overlap == row.overlap && three.pair_msd == row.pair_msd &&
          three.dense_overlap == row.dense_overlap && three.dense_pair_msd == row.dense_pair_msd);
}

MNEMO_TEST(overlap_compares_each_age_at_the_given_lags) {
    // Ages 0, 1 and 7 (never reached) at lags of 1 and 2 frames over frames 0-3: origin 0 against frames 1 and 2,
    // origin 1 against 2 and 3. The frames do not move, so every overlap is 1 and every pair MSD 0; no frame
    // holds a slab, so there are no dense pairs.
    const model::Topology topology = model::make_uniform_topology(2, {4, 0, 4});
    exec::Executor executor(1);
    analysis::OverlapFromAges overlap(topology, {7, 1, 0}, {2, 1, 0}, 1.0, executor);
    for (std::uint64_t k = 0; k < 4; ++k) {
        io::Frame frame = empty_frame(topology, 100 * k);
        for (std::size_t i = 0; i < 8; ++i) {
            place(frame, i, 1.1 * static_cast<double>(i), 0.3 * static_cast<double>(i % 3), 1.0);
        }
        overlap.add(k, frame, {});
    }
    const std::vector<analysis::OverlapFromAges::Row>& rows = overlap.rows();
    CHECK(rows.size() == 4);
    const std::array<std::array<std::uint64_t, 2>, 4> expected{{{0, 100}, {0, 200}, {100, 200}, {100, 300}}};
    for (std::size_t k = 0; k < rows.size() && k < expected.size(); ++k) {
        CHECK(rows[k].origin_step == expected[k][0] && rows[k].step == expected[k][1]);
        CHECK(rows[k].pairs == 28 - 6);
        CHECK(rows[k].overlap == 1.0 && rows[k].pair_msd == 0.0);
        CHECK(rows[k].dense_pairs == 0 && std::isnan(rows[k].dense_overlap));
    }
}

MNEMO_TEST(relaxation_time_is_where_a_stretched_exponential_reaches_one_over_e) {
    const std::vector<double> lags{1, 2, 3, 5, 7, 10, 20, 30, 50, 70, 100, 200, 300};
    const auto stretched = [&](double tau_c, double beta) {
        std::vector<double> overlaps;
        for (const double lag : lags) {
            overlaps.push_back(std::exp(-std::pow(lag / tau_c, beta)));
        }
        return overlaps;
    };
    for (const double beta : {0.2, 0.5, 1.0, 1.7}) {
        const analysis::Crossing crossing = analysis::relaxation_time(lags, stretched(37.0, beta));
        CHECK(crossing.status == analysis::Crossing::Status::kFound);
        CHECK_NEAR(crossing.tau, 37.0, 1e-9);
    }
    CHECK(analysis::relaxation_time(lags, stretched(1e4, 0.5)).status ==
          analysis::Crossing::Status::kBeyondLastLag);
    CHECK(analysis::relaxation_time(lags, stretched(0.1, 1.0)).status ==
          analysis::Crossing::Status::kBeforeFirstLag);
    std::vector<double> missing = stretched(37.0, 0.5);
    missing[4] = std::numeric_limits<double>::quiet_NaN();
    CHECK(analysis::relaxation_time(lags, missing).status == analysis::Crossing::Status::kNoData);
    // An overlap still at 1 before the crossing: F is interpolated linearly in ln tau instead.
    const std::vector<double> two_lags{1.0, 10.0};
    const analysis::Crossing linear = analysis::relaxation_time(two_lags, std::vector<double>{1.0, 0.2});
    CHECK(linear.status == analysis::Crossing::Status::kFound);
    CHECK_NEAR(std::log(linear.tau), std::log(10.0) * (1.0 - std::exp(-1.0)) / 0.8, 1e-12);
}

MNEMO_TEST(network_counts_free_sticker_slots_overall_and_per_window) {
    // Four motifs, edges 0-1 and 1-2: partners 1, 2, 1, 0, so 4 of 8 slots are free. Stickers 0 and 1 in the
    // dense window hold 1 free slot of 4; sticker 3 in the dilute window 2 of 2; sticker 2 in neither.
    const model::Topology topology = model::make_uniform_topology(2, {8, 2, 4});
    io::Frame frame = empty_frame(topology, 0);
    frame.has_graph = true;
    frame.graph.z.assign(4, 0);
    frame.graph.edges = {{0, 1}, {1, 2}};
    const analysis::NetworkRow overall = analysis::network_of_frame(topology, frame, {});
    CHECK(overall.edges == 2);
    CHECK(overall.free_slots == 0.5);
    CHECK(overall.unbound == 0.25 && overall.one_partner == 0.5 && overall.two_partners == 0.25);
    CHECK(std::isnan(overall.dense_free_slots) && std::isnan(overall.dilute_free_slots));
    std::vector<std::uint8_t> windows(topology.bead_count(), analysis::kOutsideWindows);
    windows[topology.motif_sticker[0]] = analysis::kDenseWindow;
    windows[topology.motif_sticker[1]] = analysis::kDenseWindow;
    windows[topology.motif_sticker[3]] = analysis::kDiluteWindow;
    const analysis::NetworkRow split = analysis::network_of_frame(topology, frame, windows);
    CHECK(split.dense_free_slots == 0.25);
    CHECK(split.dilute_free_slots == 1.0);
    frame.has_graph = false;
    CHECK(std::isnan(analysis::network_of_frame(topology, frame, {}).free_slots));
}

MNEMO_TEST(density_profile_reports_the_window_of_every_bead) {
    // 24 beads in a layer at z = 14-16 and 8 at z = 28.5-29.2, across the box from it, in a box 10 x 10 x 30: the
    // windows the profile hands out must hold exactly the beads its window densities count.
    const model::Topology topology = model::make_uniform_topology(4, {8, 1, 4});
    io::Frame frame = empty_frame(topology, 0);
    frame.box = {10.0, 10.0, 30.0, 0.0, 0.0, 0.0};
    for (std::size_t i = 0; i < 32; ++i) {
        const double z = i < 24 ? 14.0 + 2.0 * static_cast<double>(i) / 23.0 : 28.5 + 0.1 * static_cast<double>(i - 24);
        place(frame, i, 1.2 * static_cast<double>(i % 8), 1.1 * static_cast<double>(i / 8), z);
    }
    analysis::DensityProfile profile(topology, {0.5, 0.0, 0.0});
    std::vector<std::uint8_t> windows;
    const analysis::PhaseRow row = profile.add(frame, false, &windows);
    std::size_t dense = 0;
    std::size_t dilute = 0;
    for (const std::uint8_t window : windows) {
        dense += window == analysis::kDenseWindow ? 1 : 0;
        dilute += window == analysis::kDiluteWindow ? 1 : 0;
    }
    test::note(std::format("dense window {} beads, dilute window {}", dense, dilute));
    CHECK(windows.size() == 32 && dense == 24 && dilute == 8);
    CHECK_NEAR(static_cast<double>(dense), row.dense.beads * 100.0 * profile.dense_window(), 1e-9);
    CHECK_NEAR(static_cast<double>(dilute), row.dilute.beads * 100.0 * profile.dilute_window(), 1e-9);
}

MNEMO_TEST(analyze_command_writes_every_table) {
    const test::TempDir dir("analyze");
    cli::Options run;
    run.command = cli::Command::kRun;
    run.system.chains = 16;
    run.force_field.bend = {.kappa_spacer = 0.5, .kappa_d = 1.0, .kappa_o = 3.0, .delta = 0.1};
    run.stickers.bond_rate = 20.0;
    run.stickers.switch_rate = 2.0;
    run.stickers.dg0 = -1.0;  // O favoured, so that ladders form
    run.steps = 600;
    run.thermo_every = 100;
    run.traj_every = 50;
    run.stress_every = 10;
    run.out_dir = (dir.path() / "run").string();
    run.quiet = true;
    CHECK(app::run_md(run) == 0);
    cli::Options analyze;
    analyze.command = cli::Command::kAnalyze;
    analyze.analyze_dir = run.out_dir;
    analyze.out_dir = (dir.path() / "analysis").string();
    analyze.quiet = true;
    CHECK(app::run_analyze(analyze) == 0);
    const auto lines = [&](const char* name) {
        std::ifstream in(dir.path() / "analysis" / name);
        std::size_t count = 0;
        for (std::string line; std::getline(in, line);) {
            ++count;
        }
        return count;
    };
    test::note(std::format("rows: msd {}, msd_two_time {}, order {}, bond_survival {}, bond_memory {}",
                           lines("msd.csv") - 1, lines("msd_two_time.csv") - 1, lines("order.csv") - 1,
                           lines("bond_survival.csv") - 1, lines("bond_memory.csv") - 1));
    CHECK(lines("order.csv") == 1 + 13);  // frames 0, 50, ..., 600
    CHECK(lines("msd.csv") == 1 + 12);    // lags 50, ..., 600
    CHECK(lines("msd_two_time.csv") > 1 && lines("bond_survival.csv") > 1 && lines("bond_memory.csv") > 1);
    CHECK(lines("ladder_lengths.csv") > 1);
    CHECK(lines("stress_acf.csv") == 1 + 16);  // rows 1..60 of stress.mnm: lags of 0..15 rows
    CHECK(lines("network.csv") == 1 + 13);
    // Ages 0, 1, 2, 4, 8 at lags 1, 2, 3, 5, 7, 10 frames within frames 0-12: 6 + 6 + 6 + 5 + 3 comparisons.
    CHECK(lines("overlap_two_time.csv") == 1 + 26);
    CHECK(lines("overlap_ages.csv") == 1 + 5);
}

}  // namespace mnemo

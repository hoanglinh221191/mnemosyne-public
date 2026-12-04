// The risk set of the second link (docs/analysis.md, "Second link: risk set, anchors and resistances"): frame
// windows, rows from hand-written event logs (the hit window, anchors before the link, stability, the four
// conditions of a row), the rows file and its .npy columns, and -risk-rows over short runs at any thread count.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <format>
#include <fstream>
#include <iterator>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "analysis/risk/event_log.hpp"
#include "analysis/risk/frame_plan.hpp"
#include "analysis/risk/risk_fit.hpp"
#include "analysis/risk/risk_rows.hpp"
#include "analysis/risk/rows_file.hpp"
#include "app/commands.hpp"
#include "cli/options.hpp"
#include "graph/frame_graph.hpp"
#include "graph/shortest_path.hpp"
#include "graph/sticker_chains.hpp"
#include "io/json.hpp"
#include "linalg/spd.hpp"
#include "model/topology.hpp"
#include "simd/isa.hpp"
#include "stickers/reactions.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"

namespace mnemo {
namespace {

using analysis::risk::FrameRows;
using analysis::risk::RiskRow;
using stickers::ReactionEvent;
using stickers::ReactionKind;
using Edge = std::array<std::uint32_t, 2>;

linalg::SpdKernels best_kernels() {
    return linalg::spd_kernels(simd::resolve_isa("auto", simd::detect_cpu_features()));
}

ReactionEvent link(std::uint64_t step, std::uint32_t a, std::uint32_t b) {
    return {.step = step, .a = a, .b = b, .kind = ReactionKind::kLink};
}

ReactionEvent unlink(std::uint64_t step, std::uint32_t a, std::uint32_t b) {
    return {.step = step, .a = a, .b = b, .kind = ReactionKind::kUnlink};
}

io::GraphSnapshot snapshot(std::size_t motifs, std::set<Edge> edges) {
    io::GraphSnapshot out;
    out.z.assign(motifs, 0);
    out.edges.assign(edges.begin(), edges.end());
    return out;
}

// The graph after every event logged at a step <= `step`: what a frame written after that step holds.
io::GraphSnapshot replayed(const io::GraphSnapshot& initial, const std::vector<ReactionEvent>& events, std::uint64_t step) {
    std::set<Edge> edges(initial.edges.begin(), initial.edges.end());
    io::GraphSnapshot out = initial;
    for (const ReactionEvent& event : events) {
        if (event.step > step) {
            break;
        }
        const Edge edge{std::min(event.a, event.b), std::max(event.a, event.b)};
        if (event.kind == ReactionKind::kLink) {
            edges.insert(edge);
        } else if (event.kind == ReactionKind::kUnlink) {
            edges.erase(edge);
        } else {
            out.z[event.a] = event.kind == ReactionKind::kToO ? 1 : 0;
        }
    }
    out.edges.assign(edges.begin(), edges.end());
    return out;
}

const RiskRow* row_of(const FrameRows& rows, std::uint32_t a, std::uint32_t b) {
    for (const RiskRow& row : rows.rows) {
        if (row.a == a && row.b == b) {
            return &row;
        }
    }
    return nullptr;
}

std::size_t index_of(const FrameRows& rows, std::uint32_t a, std::uint32_t b) {
    for (std::size_t i = 0; i < rows.rows.size(); ++i) {
        if (rows.rows[i].a == a && rows.rows[i].b == b) {
            return i;
        }
    }
    throw std::logic_error(std::format("no row {}-{}", a, b));
}

// Three chains of 32 beads with stickers at beads 5, 12, 19, 26: motifs 0-3, 4-7 and 8-11.
struct ThreeChains {
    model::Topology topology = model::make_uniform_topology(3, {32, 4, 4});
    graph::StickerChains chains = graph::StickerChains::of(topology);
};

std::string file_bytes(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

}  // namespace

MNEMO_TEST(risk_frame_plan_windows_by_whole_steps) {
    std::vector<std::uint64_t> steps;
    for (std::uint64_t s = 100; s <= 1100; s += 50) {
        steps.push_back(s);
    }
    steps.insert(steps.begin() + 4, steps[3]);  // step 250 written twice, as at a segment start
    analysis::risk::WindowSpec spec;
    spec.ages = {1.0, 3.0};  // 200 and 600 steps of 0.005 from the first frame at step 100
    spec.half = 0.25;
    spec.horizon = 0.5;
    const analysis::risk::FramePlan plan = analysis::risk::plan_frames(steps, 0.005, spec);
    CHECK(plan.origin_step == 100 && plan.horizon_steps == 100);
    CHECK((plan.steps == std::vector<std::uint64_t>{250, 300, 350, 650, 700, 750}));
    CHECK((plan.window == std::vector<std::uint8_t>{0, 0, 0, 1, 1, 1}));
    CHECK(plan.frame_index.front() == 3 && steps[plan.frame_index[1]] == 300);  // the first of the two frames at 250

    const auto refused = [&](analysis::risk::WindowSpec bad, std::vector<std::uint64_t> frames) {
        try {
            (void)analysis::risk::plan_frames(frames, 0.005, bad);
        } catch (const std::invalid_argument&) {
            return true;
        }
        return false;
    };
    analysis::risk::WindowSpec bad = spec;
    bad.ages = {1.0001, 3.0};  // not a whole number of steps
    CHECK(refused(bad, steps));
    bad.ages = {1.0, 1.25};  // windows [150, 250] and [200, 300] steps after the origin overlap
    CHECK(refused(bad, steps));
    bad.ages = {4.75};  // the window reaches step 1100, the last frame: no room for the horizon
    CHECK(refused(bad, steps));
    bad = spec;
    bad.half = 0.05;  // 200 +- 10 and 600 +- 10 steps hold no frame of this run
    CHECK(refused(bad, {0, 50, 100, 150, 225, 250, 300, 350, 400, 450, 500, 550, 625, 650, 700, 800}));
    bad = spec;
    bad.horizon = 0.0;
    CHECK(refused(bad, steps));
    CHECK(refused(spec, {0, 50, 40}));  // steps going back
}

MNEMO_TEST(risk_rows_conditions_backbone_paths_and_resistances) {
    // Motif 0 is bound to 4 and 8 (degree 2, never in a row), 1 to 5. Chains 0-1 share two edges and 0-2 one;
    // chains 1-2 share none, so no row joins them, and no row lies inside a chain.
    const ThreeChains t;
    const io::GraphSnapshot graph = snapshot(12, {{0, 4}, {0, 8}, {1, 5}});
    const analysis::risk::EventLog log(graph, {}, t.chains);
    const FrameRows rows = analysis::risk::frame_rows(t.chains, graph, 100, 0, log, 10, {1.0}, best_kernels());
    CHECK(rows.rows.size() == 11 + 12);  // {1,2,3} x {4..7} without the linked 1-5, and {1,2,3} x {8..11}
    for (std::size_t i = 0; i < rows.rows.size(); ++i) {
        const RiskRow& row = rows.rows[i];
        CHECK(row.a != 0 && !(row.a == 1 && row.b == 5));
        CHECK(t.chains.chain[row.a] == 0 && t.chains.chain[row.b] != 0);
        CHECK(row.hit == 0 && row.delay == 0 && row.nanc_pre == -1 && row.stable == 1 && row.loop == 0);
        CHECK(row.nanc == (t.chains.chain[row.b] == 1 ? 2 : 1));
        if (i > 0) {
            CHECK(rows.rows[i - 1].a < row.a || (rows.rows[i - 1].a == row.a && rows.rows[i - 1].b < row.b));
        }
    }
    const RiskRow* r26 = row_of(rows, 2, 6);
    CHECK(r26 != nullptr && r26->dsum == 0 && r26->lraw == 14);  // through 1-5: 7 + 7 bonds (through 0-4: 28)
    CHECK(row_of(rows, 1, 4)->dsum == 2);
    // 3 to 11: the backbone 26 -> 12 of chain 0 (14 bonds), then stickers 12 -> 5 of chain 0 (7 bonds) in parallel
    // with the edge 1-5, chain 1 from 12 to 5 and the edge 4-0 (9), then the edge 0-8 and chain 2 from 5 to 26.
    const std::size_t i311 = index_of(rows, 3, 11);
    CHECK(rows.rows[i311].lraw == 42);
    CHECK_NEAR(rows.rf[i311], 14.0 + 63.0 / 16.0 + 1.0 + 21.0, 1e-12);
    CHECK_NEAR(rows.r2[i311], 43.0, 1e-12);  // chains 0 and 2 alone: one anchor, no loop, R2 = Lraw + 1/w
    // An edge inside chain 1 makes a loop for every row of chain 1 and none of chain 2.
    const io::GraphSnapshot looped = snapshot(12, {{0, 4}, {0, 8}, {1, 5}, {6, 7}});
    const analysis::risk::EventLog looped_log(looped, {}, t.chains);
    const FrameRows with_loop = analysis::risk::frame_rows(t.chains, looped, 100, 0, looped_log, 10, {1.0}, best_kernels());
    CHECK(row_of(with_loop, 2, 4)->loop == 1 && row_of(with_loop, 2, 9)->loop == 0);
    CHECK(row_of(with_loop, 2, 6)->dsum == 1);
}

MNEMO_TEST(risk_two_chain_shortest_path_d2) {
    // One anchor 1-5 between chains 0 and 1 and nothing else: a tree, so D2 = L = Lraw + 1 / w.
    const ThreeChains t;
    const io::GraphSnapshot tree = snapshot(12, {{1, 5}});
    const graph::FrameGraph tree_frame(t.chains, tree);
    CHECK(tree_frame.pairs().size() == 1);
    graph::TwoChainPath path;
    path.build(tree_frame, tree_frame.pairs()[0], 1.0);
    CHECK_NEAR(path.distance(3, 7), 14.0 + 1.0 + 14.0, 1e-12);
    CHECK_NEAR(path.distance(0, 4), 7.0 + 1.0 + 7.0, 1e-12);
    // An edge 5-7 inside chain 1 replaces the 14 bonds from sticker 12 to sticker 26 of chain 1 by one edge.
    const io::GraphSnapshot looped = snapshot(12, {{1, 5}, {5, 7}});
    const graph::FrameGraph frame(t.chains, looped);
    for (const double w : {1.0, 2.0}) {
        path.build(frame, frame.pairs()[0], w);
        CHECK_NEAR(path.distance(3, 7), 14.0 + 2.0 / w, 1e-12);
        CHECK_NEAR(path.distance(3, 6), 14.0 + 1.0 / w + 7.0, 1e-12);  // 12 -> 19 on chain 1 beats 1/w + 7
        CHECK_NEAR(path.distance(0, 7), 7.0 + 2.0 / w, 1e-12);
        graph::BeadTwoChainPath beads(t.topology, frame, frame.pairs()[0], w);
        for (std::uint32_t a = 0; a < 4; ++a) {
            for (std::uint32_t b = 4; b < 8; ++b) {
                CHECK_NEAR(beads.distance(a, b), path.distance(a, b), 1e-12);
            }
        }
    }
}

MNEMO_TEST(risk_rows_hit_window_includes_its_end_and_not_its_start) {
    // Frame s = 100, horizon 10. 2-6 links at step 100 (before the frame), 3-7 at 110 (the last step of the
    // window), 1-9 at 105 (chains 0-2, which leaves the stability of rows of chains 0-1 alone), 1-5 at 111.
    const ThreeChains t;
    const io::GraphSnapshot initial = snapshot(12, {{0, 4}, {0, 8}});
    const std::vector<ReactionEvent> events{link(100, 2, 6), link(105, 1, 9), link(110, 3, 7), link(111, 1, 5)};
    const analysis::risk::EventLog log(initial, events, t.chains);
    CHECK(log.link_count() == 4);
    const FrameRows at100 =
        analysis::risk::frame_rows(t.chains, replayed(initial, events, 100), 100, 0, log, 10, {1.0}, best_kernels());
    CHECK(row_of(at100, 2, 6) == nullptr);  // linked at the frame
    const RiskRow* r37 = row_of(at100, 3, 7);
    CHECK(r37 != nullptr && r37->hit == 1 && r37->delay == 10 && r37->nanc == 2 && r37->nanc_pre == 2);
    CHECK(r37->stable == 1);  // no edge between chains 0 and 1 changed in (100, 110)
    const RiskRow* r15 = row_of(at100, 1, 5);
    CHECK(r15 != nullptr && r15->hit == 0 && r15->delay == 0 && r15->nanc_pre == -1);
    CHECK(r15->stable == 0);  // 3-7 at 110 lies in (100, 110]
    const RiskRow* r19 = row_of(at100, 1, 9);
    CHECK(r19 != nullptr && r19->hit == 1 && r19->delay == 5 && r19->nanc_pre == 1 && r19->stable == 1);

    // One step later 1-5 at 111 is in (101, 111], after 3-7 has made a third anchor.
    const FrameRows at101 =
        analysis::risk::frame_rows(t.chains, replayed(initial, events, 101), 101, 0, log, 10, {1.0}, best_kernels());
    const RiskRow* later = row_of(at101, 1, 5);
    CHECK(later != nullptr && later->hit == 1 && later->delay == 10 && later->nanc == 2 && later->nanc_pre == 3);
    CHECK(later->stable == 0 && row_of(at101, 3, 7)->delay == 9);
}

MNEMO_TEST(risk_rows_anchors_before_the_link_and_a_link_broken_in_its_step) {
    // Chains 0-1 share 0-4 and 1-5 at s = 100. 0-4 breaks at 103; 2-6 links and breaks at 105 (log order); 3-7
    // links at 107. Anchors before 2-6: 2 - 1 = 1; before 3-7: 2 - 1 + 1 - 1 = 1.
    const ThreeChains t;
    const io::GraphSnapshot initial = snapshot(12, {{0, 4}, {1, 5}});
    const std::vector<ReactionEvent> events{unlink(103, 0, 4), link(105, 2, 6), unlink(105, 2, 6), link(107, 3, 7)};
    const analysis::risk::EventLog log(initial, events, t.chains);
    const FrameRows at100 =
        analysis::risk::frame_rows(t.chains, replayed(initial, events, 100), 100, 0, log, 10, {1.0}, best_kernels());
    CHECK(at100.rows.size() == 14);
    const RiskRow* r26 = row_of(at100, 2, 6);
    CHECK(r26 != nullptr && r26->hit == 1 && r26->delay == 5 && r26->nanc == 2 && r26->nanc_pre == 1 && r26->stable == 0);
    const RiskRow* r37 = row_of(at100, 3, 7);
    CHECK(r37 != nullptr && r37->hit == 1 && r37->delay == 7 && r37->nanc_pre == 1 && r37->stable == 0);
    CHECK(row_of(at100, 0, 5)->hit == 0 && row_of(at100, 0, 5)->stable == 0);

    // At s = 105 both events of that step are already in the frame: 2-6 is not linked at s, and its link at 105
    // is not in (105, 115]. Only 1-5 is left between the chains.
    const io::GraphSnapshot at105_graph = replayed(initial, events, 105);
    CHECK((at105_graph.edges == std::vector<Edge>{{1, 5}}));
    const FrameRows at105 = analysis::risk::frame_rows(t.chains, at105_graph, 105, 0, log, 10, {1.0}, best_kernels());
    const RiskRow* again = row_of(at105, 2, 6);
    CHECK(again != nullptr && again->hit == 0 && again->nanc == 1 && again->stable == 0);  // 3-7 at 107
    CHECK(row_of(at105, 3, 7)->hit == 1 && row_of(at105, 3, 7)->delay == 2 && row_of(at105, 3, 7)->nanc_pre == 1);
}

MNEMO_TEST(risk_event_log_replay_checks_and_refusals) {
    const ThreeChains t;
    const io::GraphSnapshot initial = snapshot(12, {{0, 4}, {1, 5}});
    const std::vector<ReactionEvent> events{unlink(103, 0, 4), link(105, 2, 6), unlink(105, 2, 6), link(107, 3, 7)};
    const analysis::risk::EventLog log(initial, events, t.chains);
    const std::vector<std::uint64_t> steps{100, 105, 110};
    std::vector<io::GraphSnapshot> frames{replayed(initial, events, 100), replayed(initial, events, 105),
                                          replayed(initial, events, 110)};
    CHECK(log.count_mismatches(steps, frames) == 0);
    frames[1] = replayed(initial, events, 104);  // a frame that misses nothing visible: 2-6 came and went at 105
    CHECK(log.count_mismatches(steps, frames) == 0);
    frames[1].edges.push_back({8, 9});
    frames[2] = replayed(initial, events, 106);  // 3-7 missing
    CHECK(log.count_mismatches(steps, frames) == 2);
    const auto refused = [&](std::vector<ReactionEvent> bad) {
        try {
            const analysis::risk::EventLog bad_log(initial, std::move(bad), t.chains);
            (void)bad_log.count_mismatches({}, {});
        } catch (const std::invalid_argument&) {
            return true;
        }
        return false;
    };
    CHECK(refused({link(105, 2, 6), link(104, 3, 7)}));    // steps going back
    CHECK(refused({link(105, 2, 12)}));                    // a motif out of range
    CHECK(refused({link(105, 0, 8), link(106, 0, 9)}));    // a third partner for motif 0
    CHECK(refused({unlink(105, 2, 6)}));                   // breaks an edge that is not there
    CHECK(refused({link(105, 2, 6), link(106, 2, 6)}));    // the same edge twice
    CHECK(!refused({link(105, 4, 9)}));                    // a second partner for motif 4
}

MNEMO_TEST(risk_rows_file_round_trip_and_npy_columns) {
    const ThreeChains t;
    const io::GraphSnapshot initial = snapshot(12, {{0, 4}, {0, 8}});
    const std::vector<ReactionEvent> events{link(100, 2, 6), link(105, 1, 9), link(110, 3, 7), link(111, 1, 5)};
    const analysis::risk::EventLog log(initial, events, t.chains);
    analysis::risk::RunRows run;
    run.run = "synthetic";
    run.params.weights = {0.75, 1.3};
    run.plan.origin_step = 0;
    run.plan.horizon_steps = 10;
    run.dt = 0.005;
    run.chains = 3;
    run.motifs = 12;
    run.beads = t.topology.bead_count();
    for (const std::uint64_t s : {100U, 101U}) {
        run.plan.steps.push_back(s);
        run.plan.window.push_back(static_cast<std::uint8_t>(s - 100));
        run.frames.push_back(analysis::risk::frame_rows(t.chains, replayed(initial, events, s), s,
                                                        static_cast<std::uint8_t>(s - 100), log, 10,
                                                        run.params.weights, best_kernels()));
        run.checks.rows += run.frames.back().rows.size();
    }
    run.checks.frames = 2;
    const test::TempDir dir("risk_rows_file");
    analysis::risk::write_rows_file(dir.path() / "risk_rows.mnm", run);
    std::vector<FrameRows> back;
    const analysis::risk::RowsHeader header =
        analysis::risk::read_rows_file(dir.path() / "risk_rows.mnm", [&](FrameRows&& f) { back.push_back(std::move(f)); });
    CHECK(header.frames == 2 && header.rows == run.checks.rows && header.weights == run.params.weights);
    CHECK(header.horizon_steps == 10 && header.motifs == 12);
    CHECK(back.size() == 2);
    std::size_t total = 0;
    for (std::size_t f = 0; f < 2; ++f) {
        const FrameRows& a = run.frames[f];
        const FrameRows& b = back[f];
        CHECK(a.step == b.step && a.window == b.window && a.rows.size() == b.rows.size());
        for (std::size_t i = 0; i < a.rows.size(); ++i) {
            const RiskRow& x = a.rows[i];
            const RiskRow& y = b.rows[i];
            CHECK(x.a == y.a && x.b == y.b && x.lraw == y.lraw && x.delay == y.delay && x.nanc == y.nanc &&
                  x.nanc_pre == y.nanc_pre && x.dsum == y.dsum && x.lab == y.lab && x.loop == y.loop &&
                  x.hit == y.hit && x.stable == y.stable);
        }
        CHECK(std::memcmp(a.rf.data(), b.rf.data(), a.rf.size() * sizeof(double)) == 0 && a.rf.size() == b.rf.size());
        CHECK(std::memcmp(a.r2.data(), b.r2.data(), a.r2.size() * sizeof(double)) == 0 && a.r2.size() == b.r2.size());
        total += a.rows.size();
    }
    // A damaged byte is refused.
    std::filesystem::copy_file(dir.path() / "risk_rows.mnm", dir.path() / "bad.mnm");
    test::flip_byte(dir.path() / "bad.mnm", std::filesystem::file_size(dir.path() / "bad.mnm") - 20);
    bool refused = false;
    try {
        (void)analysis::risk::read_rows_file(dir.path() / "bad.mnm", [](FrameRows&&) {});
    } catch (const std::exception&) {
        refused = true;
    }
    CHECK(refused);

    analysis::risk::write_rows_npy(dir.path() / "npy", run);
    const auto column = [&](const char* name, const char* descr, std::size_t width) {
        const std::string bytes = file_bytes(dir.path() / "npy" / std::format("{}.npy", name));
        CHECK(bytes.substr(0, 6) == std::string("\x93NUMPY", 6));
        const std::size_t header_len = static_cast<std::size_t>(static_cast<unsigned char>(bytes[8])) |
                                       (static_cast<std::size_t>(static_cast<unsigned char>(bytes[9])) << 8U);
        const std::string text = bytes.substr(10, header_len);
        CHECK(text.find(std::format("'descr': '{}'", descr)) != std::string::npos);
        CHECK(text.find(std::format("'shape': ({},)", total)) != std::string::npos);
        CHECK(bytes.size() == 10 + header_len + total * width);
        return bytes.substr(10 + header_len);
    };
    const std::string a = column("a", "<i4", 4);
    std::int32_t first_a = 0;
    std::memcpy(&first_a, a.data(), 4);
    CHECK(first_a == static_cast<std::int32_t>(run.frames[0].rows[0].a));
    (void)column("step", "<i8", 8);
    (void)column("win", "|i1", 1);
    (void)column("hit", "|b1", 1);
    (void)column("nanc_pre", "<i2", 2);
    const std::string rf = column("Rf_075", "<f8", 8);
    CHECK(std::memcmp(rf.data(), run.frames[0].rf.data(), 8) == 0);
    (void)column("R2_13", "<f8", 8);
}

MNEMO_TEST(risk_rows_command_is_the_same_at_any_thread_count) {
    // Two short runs; ages 1 and 2 tau0 +- 0.25 with a horizon of 0.5 (frames every 0.25 tau0 over 3 tau0). Runs
    // in parallel (3 threads), frames in parallel (3 threads on one run) and one thread must write the same bytes.
    const test::TempDir dir("risk_rows_command");
    for (const std::uint64_t seed : {1U, 2U}) {
        cli::Options run;
        run.command = cli::Command::kRun;
        run.system.chains = 16;
        run.force_field.bend = {.kappa_spacer = 0.5, .kappa_d = 1.0, .kappa_o = 3.0, .delta = 0.1};
        run.stickers.bond_rate = 20.0;
        run.stickers.switch_rate = 2.0;
        run.stickers.dg0 = -1.0;
        run.seed = seed;
        run.steps = 600;
        run.thermo_every = 100;
        run.traj_every = 50;
        run.out_dir = (dir.path() / "runs" / std::format("seed{}", seed)).string();
        run.quiet = true;
        CHECK(app::run_md(run) == 0);
    }
    const auto rows = [&](const std::filesystem::path& input, const char* out, std::size_t threads, const char* simd) {
        cli::Options options;
        options.command = cli::Command::kRiskRows;
        options.risk.input = input.string();
        options.risk.ages = {1.0, 2.0};
        options.risk.half = 0.25;
        options.risk.horizon = 0.5;
        options.risk.npy = true;
        options.threads = threads;
        options.simd = simd;
        options.out_dir = (dir.path() / out).string();
        options.quiet = true;
        CHECK(app::run_risk_rows(options) == 0);
    };
    rows(dir.path() / "runs", "one", 1, "auto");
    rows(dir.path() / "runs", "three", 3, "auto");
    rows(dir.path() / "runs" / "seed1", "single", 3, "auto");
    rows(dir.path() / "runs", "scalar", 2, "scalar");
    std::size_t total = 0;
    for (const char* seed : {"seed1", "seed2"}) {
        const std::string one = file_bytes(dir.path() / "one" / seed / "risk_rows.mnm");
        CHECK(!one.empty());
        CHECK(one == file_bytes(dir.path() / "three" / seed / "risk_rows.mnm"));
        CHECK(file_bytes(dir.path() / "one" / seed / "npy" / "Rf_13.npy") ==
              file_bytes(dir.path() / "three" / seed / "npy" / "Rf_13.npy"));
        // Scalar kernels: the same rows, resistances to rounding.
        std::vector<FrameRows> a;
        std::vector<FrameRows> b;
        (void)analysis::risk::read_rows_file(dir.path() / "one" / seed / "risk_rows.mnm",
                                             [&](FrameRows&& f) { a.push_back(std::move(f)); });
        (void)analysis::risk::read_rows_file(dir.path() / "scalar" / seed / "risk_rows.mnm",
                                             [&](FrameRows&& f) { b.push_back(std::move(f)); });
        CHECK(a.size() == 6 && a.size() == b.size());
        double worst = 0.0;
        for (std::size_t f = 0; f < a.size(); ++f) {
            CHECK(a[f].rows.size() == b[f].rows.size() && a[f].step == b[f].step);
            total += a[f].rows.size();
            for (std::size_t i = 0; i < a[f].rf.size(); ++i) {
                worst = std::max({worst, std::abs(a[f].rf[i] - b[f].rf[i]) / a[f].rf[i],
                                  std::abs(a[f].r2[i] - b[f].r2[i]) / a[f].r2[i]});
            }
        }
        CHECK(worst < 1e-13);
    }
    // One run alone writes into -out itself, rows identical to the same run among two.
    CHECK(file_bytes(dir.path() / "single" / "risk_rows.mnm").size() > 0);
    std::vector<FrameRows> single;
    std::vector<FrameRows> among;
    (void)analysis::risk::read_rows_file(dir.path() / "single" / "risk_rows.mnm",
                                         [&](FrameRows&& f) { single.push_back(std::move(f)); });
    (void)analysis::risk::read_rows_file(dir.path() / "one" / "seed1" / "risk_rows.mnm",
                                         [&](FrameRows&& f) { among.push_back(std::move(f)); });
    CHECK(single.size() == among.size());
    for (std::size_t f = 0; f < single.size(); ++f) {
        CHECK(single[f].rf == among[f].rf && single[f].rows.size() == among[f].rows.size());
    }
    test::note(std::format("two runs, 6 frames each: {} rows", total));
    CHECK(total > 0);
    std::ifstream summary(dir.path() / "one" / "risk_rows_summary.csv");
    std::size_t lines = 0;
    for (std::string line; std::getline(summary, line);) {
        ++lines;
    }
    CHECK(lines == 3);

    // -risk-fit on these rows (every row in the domain), then -risk-score on two systems of the same two runs: the
    // same bytes at any thread count.
    const auto fit = [&](const char* out, std::size_t threads) {
        cli::Options options;
        options.command = cli::Command::kRiskFit;
        options.risk.input = (dir.path() / "one").string();
        options.risk.rmin = 0.0;
        options.threads = threads;
        options.out_dir = (dir.path() / out).string();
        options.quiet = true;
        CHECK(app::run_risk_fit(options) == 0);
    };
    fit("fit1", 1);
    fit("fit3", 3);
    const std::string coef_text = file_bytes(dir.path() / "fit1" / "coef.json");
    CHECK(coef_text == file_bytes(dir.path() / "fit3" / "coef.json"));
    const io::Json coef = io::parse_json(coef_text);
    CHECK(coef.at("files").number() == 2.0 && coef.at("rows_total").number() == static_cast<double>(total));
    CHECK(coef.at("fits").members().size() == 2 && coef.at("fits").members()[0].first == "0.75");
    const io::Json& cell = coef.at("fits").at("1.3").at("2");
    CHECK(cell.at("rows").number() > 0.0 && cell.at("models").members().size() == 5);
    CHECK(cell.at("models").at("ML+R2").at("beta").items().size() == 2);
    CHECK(cell.at("models").at("M0").at("alpha").items().size() == analysis::risk::kStrata);
    test::note(std::format("risk fit: w 1.3 age 2: {} rows, {} events", cell.at("rows").number(),
                           cell.at("events").number()));

    for (const char* system : {"x", "y"}) {
        for (const char* seed : {"seed1", "seed2"}) {
            std::filesystem::create_directories(dir.path() / "systems" / system / seed);
            std::filesystem::copy_file(dir.path() / "one" / seed / "risk_rows.mnm",
                                       dir.path() / "systems" / system / seed / "risk_rows.mnm");
        }
    }
    const auto score = [&](const char* out, std::size_t threads) {
        cli::Options options;
        options.command = cli::Command::kRiskScore;
        options.risk.input = (dir.path() / "systems").string();
        options.risk.coef = (dir.path() / "fit1" / "coef.json").string();
        options.risk.rmin = 0.0;
        options.risk.boot = 64;
        options.risk.claim = "1.3:x";
        options.seed = 5;
        options.threads = threads;
        options.out_dir = (dir.path() / out).string();
        options.quiet = true;
        CHECK(app::run_risk_score(options) == 0);
    };
    score("score1", 1);
    score("score3", 3);
    const std::string score_text = file_bytes(dir.path() / "score1" / "score.json");
    CHECK(score_text == file_bytes(dir.path() / "score3" / "score.json"));
    const io::Json scored = io::parse_json(score_text);
    CHECK(scored.at("nboot").number() == 64.0 && scored.at("seed").number() == 5.0);
    const io::Json& x = scored.at("by_w").at("1.3").at("x");
    const io::Json& y = scored.at("by_w").at("1.3").at("y");
    CHECK(x.at("extra").at("rows_all").number() == static_cast<double>(total));
    CHECK(x.at("T1").at("O_over_E").number() == y.at("T1").at("O_over_E").number());
    CHECK(x.at("T1").at("events").number() == cell.at("events").number() +
                                                  coef.at("fits").at("1.3").at("1").at("events").number());
    CHECK(scored.at("transfer_claim").at("replicate").string() == "x");
    // The locked file is checked: a changed byte stops the score.
    std::filesystem::copy_file(dir.path() / "fit1" / "coef.json.sha256", dir.path() / "keep.sha256");
    std::ofstream(dir.path() / "fit1" / "coef.json.sha256") << std::string(64, '0') << "  coef.json\n";
    bool refused = false;
    try {
        score("score_bad", 1);
    } catch (const std::exception&) {
        refused = true;
    }
    CHECK(refused);
}

}  // namespace mnemo

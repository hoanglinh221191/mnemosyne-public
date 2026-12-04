// Rule v3 of the endpoint family (proposal v3 of 12 Nov 2026; docs/analysis.md, "Rule v3"): sustained falls, the
// operating dg0 and d*, the choice of the endpoint, and -order-endpoints with -order-operating.
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

#include "analysis/endpoint_family.hpp"
#include "analysis/endpoint_operating.hpp"
#include "app/commands.hpp"
#include "cli/options.hpp"
#include "cli/parse_arguments.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"

namespace mnemo {
namespace {

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

// A run of frames 10 tau0 apart from 0 with these largest components.
analysis::FamilyRun run_of(const std::vector<std::size_t>& largest) {
    analysis::FamilyRun run;
    for (std::size_t k = 0; k < largest.size(); ++k) {
        run.times.push_back(10.0 * static_cast<double>(k));
    }
    run.largest = largest;
    run.s.assign(largest.size(), 0.1);
    return run;
}

// An outcome with an event (followed or not) or a censoring, as operating_table reads it.
analysis::EndpointOutcome outcome_of(bool found, bool followed) {
    analysis::EndpointOutcome outcome;
    outcome.event.frames = 100;
    outcome.event.last_frame = 1000.0;
    outcome.event.found = found;
    outcome.event.time = found ? 100.0 : 500.0;
    outcome.event.confirmed = found ? 100.0 : kNan;
    outcome.followed = found && followed;
    return outcome;
}

// A profile after the confirmation: its longest stretch below L/2 among `frames`, with K = 50.
analysis::FallProfile profile_of(std::size_t longest, bool median = false) {
    analysis::FallProfile profile;
    profile.stretch = 50;
    profile.frames = 900;
    profile.below = longest;
    profile.longest = longest;
    profile.median_below = median;
    return profile;
}

std::size_t lines(const std::filesystem::path& path) {
    std::ifstream in(path);
    std::size_t count = 0;
    for (std::string line; std::getline(in, line);) {
        ++count;
    }
    return count;
}

}  // namespace

MNEMO_TEST(sustained_falls_need_k_frames_in_a_row) {
    // L = 8, so below L/2 means 3 motifs or fewer; confirmation at 50 (frame 5); K = 5 frames. After it: one frame
    // below at 60, four (K - 1) at 100-130, five (K) at 160-200, and five more that end the run at 350-390. A stretch
    // of six before the confirmation is left out.
    std::vector<std::size_t> largest(40, 10);
    for (std::size_t k = 0; k < 5; ++k) {
        largest[k] = 0;
    }
    largest[6] = 2;
    for (std::size_t k = 10; k < 14; ++k) {
        largest[k] = 1;
    }
    for (std::size_t k = 16; k < 21; ++k) {
        largest[k] = 3;
    }
    for (std::size_t k = 35; k < 40; ++k) {
        largest[k] = 0;
    }
    largest[5] = 0;
    analysis::FamilyRun run = run_of(largest);
    {
        const analysis::FallProfile p = analysis::fall_profile(run, 50.0, 8, 5);
        CHECK(p.stretch == 5 && p.frames == 34 && p.below == 15 && p.longest == 5 && p.falls());
        CHECK(p.sustained == 160.0 && p.final_size == 0 && p.median_below);
    }
    // Without the stretch at 160-200 the one that ends the run counts.
    for (std::size_t k = 16; k < 21; ++k) {
        run.largest[k] = 10;
    }
    CHECK(analysis::fall_profile(run, 50.0, 8, 5).sustained == 350.0);
    // Shortened to four frames it does not: K - 1 in a row is no sustained fall.
    run.largest[35] = 10;
    {
        const analysis::FallProfile p = analysis::fall_profile(run, 50.0, 8, 5);
        CHECK(p.longest == 4 && !p.falls() && std::isnan(p.sustained) && p.final_size == 0);
    }
    // One frame below is a fall only with K = 1; at L = 2 (below: no motif) only the last four frames count.
    CHECK(analysis::fall_profile(run, 50.0, 8, 1).sustained == 60.0);
    CHECK(analysis::fall_profile(run, 50.0, 2, 4).sustained == 360.0);
    // A confirmation at the last frame leaves no frame after it; no event, no profile.
    CHECK(analysis::fall_profile(run, 390.0, 8, 5).frames == 0);
    CHECK(analysis::fall_profile(run, kNan, 8, 5).frames == 0);
    CHECK_THROWS((void)analysis::fall_profile(run, 50.0, 8, 0), std::invalid_argument);

    // The median of a window of K frames: odd K needs most frames below L/2. With even K and an even split it is the
    // mean of the two middle values: (3 + 4) / 2 is below 4, (3 + 5) / 2 is not.
    const auto median = [](const std::vector<std::size_t>& values, std::size_t k) {
        return analysis::fall_profile(run_of(values), -1.0, 8, k).median_below;
    };
    CHECK(!median({3, 10, 10, 3, 10}, 3) && median({3, 3, 10}, 3) && median({10, 3, 3}, 3));
    CHECK(median({3, 2, 4, 9}, 4) && !median({3, 1, 5, 9}, 4) && median({1, 2, 3, 9}, 4));
    CHECK(!median({1, 9, 9, 9}, 4));
}

MNEMO_TEST(window_frames_is_the_sbar_window) {
    std::vector<double> times;
    for (std::size_t k = 0; k <= 100; ++k) {
        times.push_back(10.0 * static_cast<double>(k));
    }
    const std::vector<double> s(times.size(), 0.1);
    CHECK(analysis::window_frames(times, 500.0) == 50);
    CHECK(analysis::window_frames(times, 500.0) == analysis::s_bar(times, s, 500.0).frames);
    CHECK(analysis::window_frames(times, 4.0) == 1);
    CHECK(analysis::window_frames(std::vector<double>{0.0}, 500.0) == 0);
    times[7] = 71.0;
    CHECK_THROWS((void)analysis::window_frames(times, 500.0), std::invalid_argument);
}

MNEMO_TEST(operating_dg0_needs_followed_events_and_a_contiguous_d_star) {
    // Four runs at each of dg0 0, +0.1 and +0.2, under two endpoints, E(16, 0) and E(16, 200).
    //   E(16, 0):   0: four followed events, none falls      -> operating
    //              +0.1: four events, one of them followed     -> (a) fails, although every run has an event
    //              +0.2: four followed events, none falls      -> operating, but d* stops at 0
    //   E(16, 200): 0: four followed events, one falls (25 %)   -> not operating, so no d*
    //              +0.1 and +0.2: four followed, none falls      -> operating
    std::vector<std::vector<analysis::EndpointOutcome>> outcomes;
    std::vector<std::vector<analysis::FallProfile>> profiles;
    std::vector<double> dg0;
    for (const double d : {0.0, 0.1, 0.2}) {
        for (std::size_t r = 0; r < 4; ++r) {
            outcomes.push_back({outcome_of(true, d != 0.1 || r == 0), outcome_of(true, true)});
            profiles.push_back({profile_of(r == 1 ? 49 : 0, r == 1), profile_of(d == 0.0 && r == 2 ? 120 : 1)});
            dg0.push_back(d);
        }
    }
    const analysis::FamilyRule rule;
    const std::vector<analysis::OperatingRow> table = analysis::operating_table(
        outcomes, profiles, dg0, std::vector<std::size_t>{16}, std::vector<double>{0.0, 200.0}, rule);
    CHECK(table.size() == 2 && table[0].cells.size() == 3 && table[1].cells.size() == 3);
    const analysis::OperatingRow& first = table[0];
    CHECK(first.cells[0].dg0 == 0.0 && first.cells[0].runs == 4 && first.cells[0].followed == 4 &&
          first.cells[0].operating());
    CHECK(first.cells[1].events == 4 && first.cells[1].followed == 1 && !first.cells[1].enough &&
          first.cells[1].committed && !first.cells[1].operating());
    CHECK(first.cells[2].operating() && first.d_star == 0.0 && first.highest == 0.2);
    // 49 frames below L/2 is no sustained fall at K = 50, but a single frame, a K-20 one and a median one.
    CHECK(first.cells[0].sustained == 0 && first.cells[0].single == 1 && first.cells[0].short_falls == 1 &&
          first.cells[0].long_falls == 0 && first.cells[0].median_falls == 1);
    const analysis::OperatingRow& second = table[1];
    CHECK(second.cells[0].sustained == 1 && second.cells[0].long_falls == 1 && !second.cells[0].committed);
    CHECK(second.cells[1].operating() && second.cells[2].operating());
    CHECK(!second.has_d_star() && second.highest == 0.2);
    // Censored runs count among the runs, not among the events.
    outcomes[4][0] = outcome_of(false, false);
    const std::vector<analysis::OperatingRow> fewer = analysis::operating_table(
        outcomes, profiles, dg0, std::vector<std::size_t>{16}, std::vector<double>{0.0, 200.0}, rule);
    CHECK(fewer[0].cells[1].runs == 4 && fewer[0].cells[1].events == 3);
    CHECK_THROWS((void)analysis::operating_table(outcomes, profiles, std::vector<double>{0.0}, std::vector<std::size_t>{16},
                                                 std::vector<double>{0.0, 200.0}, rule),
                 std::invalid_argument);
}

MNEMO_TEST(rule_v3_chooses_the_endpoint_then_its_d_star) {
    // E(16, 0) with d* = 0 comes before E(16, 200) with d* = +0.1: the endpoint first, its d* after.
    std::vector<analysis::EndpointRow> rows(4);
    std::vector<analysis::OperatingRow> operating(4);
    const std::size_t sizes[] = {16, 16, 24, 24};
    const double persists[] = {0.0, 200.0, 0.0, 200.0};
    const double stars[] = {0.0, 0.1, kNan, 0.2};
    for (std::size_t e = 0; e < 4; ++e) {
        rows[e].size = operating[e].size = sizes[e];
        rows[e].persist = operating[e].persist = persists[e];
        rows[e].background = rows[e].specificity = rows[e].sensitivity = true;
        operating[e].d_star = stars[e];
    }
    CHECK(analysis::chosen_operating(rows, operating) == 0);
    // Without criterion 3 the first goes; the next with criteria 1-3 and a d* is E(16, 200).
    rows[0].sensitivity = false;
    CHECK(analysis::chosen_operating(rows, operating) == 1);
    // Criterion 4 of rule v2 plays no part.
    rows[1].commitment = false;
    CHECK(analysis::chosen_operating(rows, operating) == 1);
    rows[1].background = false;
    CHECK(analysis::chosen_operating(rows, operating) == 3);
    operating[3].d_star = kNan;
    CHECK(analysis::chosen_operating(rows, operating) == static_cast<std::size_t>(-1));
}

MNEMO_TEST(order_endpoints_rule_v3_tables) {
    // Two model runs, two operating runs and one control run; rule v2 alone writes no table of rule v3.
    const test::TempDir dir("order_operating");
    const char* sets[] = {"model", "model", "operating", "operating", "control"};
    for (std::uint64_t seed = 1; seed <= 5; ++seed) {
        cli::Options run;
        run.command = cli::Command::kRun;
        run.seed = 10 + seed;
        run.system.chains = 16;
        run.stickers.bond_rate = 20.0;
        run.stickers.switch_rate = 2.0;
        run.stickers.dg0 = -1.0;
        run.steps = 400;
        run.thermo_every = 100;
        run.traj_every = 50;
        run.out_dir = (dir.path() / "runs" / sets[seed - 1] / std::format("r{}", seed)).string();
        run.quiet = true;
        CHECK(app::run_md(run) == 0);
    }
    cli::Options endpoints;
    endpoints.command = cli::Command::kOrderEndpoints;
    endpoints.order_runs = (dir.path() / "runs" / "model").string();
    endpoints.order_negatives = (dir.path() / "runs" / "control").string();
    endpoints.order_bend_cost = 3.6;
    endpoints.threads = 2;
    endpoints.out_dir = (dir.path() / "v2").string();
    endpoints.quiet = true;
    cli::validate(endpoints);
    CHECK(app::run_order_endpoints(endpoints) == 0);
    CHECK(!std::filesystem::exists(dir.path() / "v2" / "endpoint_operating.csv"));
    CHECK(lines(dir.path() / "v2" / "endpoint_runs.csv") == 1 + 3);

    endpoints.order_operating = (dir.path() / "runs" / "operating").string();
    endpoints.out_dir = (dir.path() / "v3").string();
    cli::validate(endpoints);
    CHECK(app::run_order_endpoints(endpoints) == 0);
    CHECK(lines(dir.path() / "v3" / "endpoint_runs.csv") == 1 + 5);
    CHECK(lines(dir.path() / "v3" / "endpoint_operating.csv") == 1 + 25);  // one dg0
    // Runs of 2 tau0 tell something only about Dt = 0. For each of those five endpoints three rows: the model and
    // the operating runs, unclassified (too short for an sbar window), and the control.
    CHECK(lines(dir.path() / "v3" / "endpoint_by_dg0.csv") == 1 + 5 * 3);
    CHECK(std::filesystem::exists(dir.path() / "v3" / "endpoint_operating_events.csv"));
    {
        std::ifstream in(dir.path() / "v3" / "endpoint_runs.csv");
        std::string header;
        std::getline(in, header);
        std::size_t control = 0;
        for (std::string row; std::getline(in, row);) {
            control += row.find(",neg1,") != std::string::npos ? 1 : 0;
        }
        CHECK(control == 1);  // the operating runs are model runs
    }
    // A run in two lists is refused; -order-operating belongs to -order-endpoints.
    endpoints.order_operating = endpoints.order_runs;
    CHECK_THROWS(app::run_order_endpoints(endpoints), std::runtime_error);
    cli::Options other;
    other.order_operating = "runs";
    CHECK_THROWS(cli::validate(other), std::invalid_argument);
    const std::vector<std::string_view> arguments{"-order-operating", "grid2.txt"};
    cli::apply_command_line(arguments, other);
    CHECK(other.order_operating == "grid2.txt");
}

}  // namespace mnemo

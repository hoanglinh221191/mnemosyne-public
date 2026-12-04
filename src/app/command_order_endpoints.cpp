// -order-endpoints: the endpoint family E(L, Dt) on O-O components over the development runs, the four criteria of
// the selection rule and the endpoint they choose (docs/analysis.md, "O-O components and the endpoint family"). The
// model runs come from the option, the matched-control runs (Neg1) from -order-negatives. Files in -out:
//   endpoint_runs.csv        per run: its group by sbar, dg0, s_iso, the frames read
//   endpoint_events.csv      per run and endpoint: T_order or the censoring time, the birth, the commitment check
//   endpoint_family.csv      per endpoint: runs and events by group, the four criteria, the endpoint chosen
//   largest_components.csv   per run and frame: s, the largest O-O component, its Pbar2 and null
// With -order-operating, rule v3 as well (order_operating.cpp): the runs it lists join the model runs for criteria
// 1-3, and criterion 4 is judged on them alone, at each of their dg0 (endpoint_operating*.csv, endpoint_by_dg0.csv).
#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <optional>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "analysis/endpoint_family.hpp"
#include "analysis/endpoint_scan.hpp"
#include "analysis/run_reader.hpp"
#include "analysis/survival.hpp"
#include "app/analyze_order.hpp"
#include "app/commands.hpp"
#include "app/order_operating.hpp"
#include "core/output.hpp"
#include "exec/executor.hpp"

namespace mnemo::app {
namespace {

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr double kNormal975 = 1.959963984540054;  // the standard normal quantile at 0.975

std::ofstream open_table(const std::filesystem::path& path, std::string_view header) {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error(std::format("cannot write {}", path.string()));
    }
    out << header << '\n';
    return out;
}

std::string number(double value) { return std::isnan(value) ? std::string("nan") : std::format("{:.10g}", value); }

std::string rate(std::size_t count, std::size_t runs) {
    return runs > 0 ? number(static_cast<double>(count) / static_cast<double>(runs)) : std::string("nan");
}

struct RunScan {
    std::filesystem::path dir;
    bool control = false;
    double dg0 = 0.0;
    double s_iso = 0.0;
    analysis::FamilyRun run;
    std::vector<analysis::ComponentFrame> frames;
    std::string stop;  // why the frames ended early, if they did
};

RunScan scan_run(const std::filesystem::path& dir, bool control, const cli::Options& options) {
    analysis::FrameStream frames(dir / "traj.mnm");
    const analysis::RunInfo& info = frames.info();
    RunScan scan;
    scan.dir = dir;
    scan.control = control;
    scan.dg0 = info.options.stickers.dg0;
    scan.s_iso = analysis::isolated_fraction(scan.dg0, options.order_bend_cost);
    analysis::EndpointScan endpoint(analysis::kFamilySizes, options.order_shuffles, quench_time(options, info));
    while (const std::optional<io::Frame> frame = frames.next()) {
        if (const std::optional<analysis::ComponentFrame> row = endpoint.add(info.topology, *frame)) {
            scan.frames.push_back(*row);
        }
    }
    scan.run = endpoint.run(control, scan.s_iso);
    scan.stop = frames.stop_reason();
    return scan;
}

std::string_view status_of(const analysis::OrderEvent& event) {
    return event.found ? "event" : event.frames == 0 ? "no_frames" : analysis::usable(event) ? "censored" : "short";
}

// Whether E(L, 2 Dt) picks the window of E(L, Dt): empty without an event at Dt.
std::string_view double_text(const analysis::EndpointOutcome& outcome) {
    if (!outcome.event.found) {
        return "";
    }
    if (!outcome.double_found) {
        return "none";
    }
    return outcome.double_window == outcome.event.window ? "same" : "other";
}

}  // namespace

int run_order_endpoints(const cli::Options& options) {
    const std::vector<std::filesystem::path> model = order_run_directories(options.order_runs);
    const std::vector<std::filesystem::path> controls = order_run_directories(options.order_negatives);
    const std::vector<std::filesystem::path> operating = options.order_operating.empty()
                                                             ? std::vector<std::filesystem::path>{}
                                                             : order_run_directories(options.order_operating);
    // Model runs, then the operating runs (model runs too), then the controls.
    std::vector<std::filesystem::path> dirs = model;
    dirs.insert(dirs.end(), operating.begin(), operating.end());
    dirs.insert(dirs.end(), controls.begin(), controls.end());
    const std::size_t first_control = model.size() + operating.size();
    std::set<std::filesystem::path> seen;
    for (const std::filesystem::path& dir : dirs) {
        if (!seen.insert(std::filesystem::weakly_canonical(dir)).second) {
            throw std::runtime_error(std::format("{} is listed twice among the runs of -order-endpoints", dir.string()));
        }
    }
    const std::filesystem::path out(options.out_dir);
    std::filesystem::create_directories(out);

    // The runs are independent: whichever worker is free takes the next.
    std::vector<RunScan> scans(dirs.size());
    exec::Executor executor(std::min(options.threads, dirs.size()));
    executor.for_each_dynamic(dirs.size(), [&](std::size_t k, std::size_t) {
        try {
            scans[k] = scan_run(dirs[k], k >= first_control, options);
        } catch (const std::exception& error) {
            throw std::runtime_error(std::format("{}: {}", dirs[k].string(), error.what()));
        }
    });

    const analysis::FamilyRule rule;
    const std::span<const std::size_t> sizes(analysis::kFamilySizes);
    const std::span<const double> persists(analysis::kFamilyTimes);
    std::vector<analysis::SBar> bars;
    std::vector<analysis::RunGroup> groups;
    std::vector<std::vector<analysis::EndpointOutcome>> outcomes(scans.size());
    for (std::size_t r = 0; r < scans.size(); ++r) {
        const analysis::FamilyRun& run = scans[r].run;
        bars.push_back(analysis::s_bar(run.times, run.s, rule.s_window));
        groups.push_back(analysis::classify(run.control, bars.back(), run.s_iso, rule));
        for (std::size_t i = 0; i < sizes.size(); ++i) {
            for (const double persist : persists) {
                outcomes[r].push_back(analysis::endpoint_outcome(run, i, sizes[i], persist, rule));
            }
        }
    }
    const std::vector<analysis::EndpointRow> rows = analysis::family_table(outcomes, groups, sizes, persists, rule);
    const std::size_t chosen = analysis::chosen_endpoint(rows);

    std::ofstream runs_table = open_table(out / "endpoint_runs.csv",
                                          "run,group,dg0,s_iso,frames,first_frame,last_frame,sbar_frames,sbar_max,"
                                          "sbar_last,largest_max");
    for (std::size_t r = 0; r < scans.size(); ++r) {
        const RunScan& scan = scans[r];
        const analysis::FamilyRun& run = scan.run;
        const std::size_t largest = run.largest.empty() ? 0 : *std::max_element(run.largest.begin(), run.largest.end());
        runs_table << std::format("{},{},{},{},{},{},{},{},{},{},{}\n", csv_field(scan.dir.string()),
                                  analysis::group_name(groups[r]), number(scan.dg0), number(scan.s_iso),
                                  run.times.size(), run.times.empty() ? std::string("nan") : number(run.times.front()),
                                  run.times.empty() ? std::string("nan") : number(run.times.back()), bars[r].frames,
                                  number(bars[r].max), number(bars[r].last), largest);
    }
    std::ofstream events = open_table(out / "endpoint_events.csv",
                                      "run,group,size,persist,status,t_order,start_step,confirmed,start_size,"
                                      "start_pbar2,birth,growth,follow_up,followed,fall,double_window");
    for (std::size_t r = 0; r < scans.size(); ++r) {
        for (std::size_t e = 0; e < rows.size(); ++e) {
            const analysis::EndpointOutcome& outcome = outcomes[r][e];
            const analysis::OrderEvent& event = outcome.event;
            events << std::format(
                "{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}\n", csv_field(scans[r].dir.string()),
                analysis::group_name(groups[r]), rows[e].size, number(rows[e].persist), status_of(event),
                number(event.time), event.found ? std::to_string(event.start_step) : std::string("nan"),
                number(event.confirmed), event.start_size, number(event.found ? event.start_lambda : kNan),
                number(outcome.birth), number(event.found ? event.time - outcome.birth : kNan),
                number(outcome.follow_up), outcome.followed ? 1 : 0, number(outcome.fall), double_text(outcome));
        }
    }
    std::ofstream family = open_table(out / "endpoint_family.csv",
                                      "size,persist,neg1_runs,neg1_events,neg1_wilson_high,neg2_runs,neg2_events,"
                                      "neg2_rate,neg2_wilson_low,neg2_wilson_high,pos_runs,pos_events,pos_rate,"
                                      "pos_wilson_low,pos_wilson_high,unclassified_runs,unclassified_events,"
                                      "model_events,same_window,followed,fell,fall_rate,fall_wilson_high,"
                                      "background,specificity,sensitivity,commitment,meets,chosen");
    for (std::size_t e = 0; e < rows.size(); ++e) {
        const analysis::EndpointRow& row = rows[e];
        const analysis::GroupCount& neg1 = row.groups[static_cast<std::size_t>(analysis::RunGroup::kNegative1)];
        const analysis::GroupCount& neg2 = row.groups[static_cast<std::size_t>(analysis::RunGroup::kNegative2)];
        const analysis::GroupCount& pos = row.groups[static_cast<std::size_t>(analysis::RunGroup::kPositive)];
        const analysis::GroupCount& other = row.groups[static_cast<std::size_t>(analysis::RunGroup::kUnclassified)];
        const auto wilson = [](std::size_t count, std::size_t runs) {
            return runs > 0 ? analysis::wilson_interval(count, runs, kNormal975)
                            : analysis::ProportionInterval{kNan, kNan};
        };
        family << std::format("{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}\n",
                              row.size, number(row.persist), neg1.runs, neg1.events,
                              number(wilson(neg1.events, neg1.runs).high), neg2.runs, neg2.events,
                              rate(neg2.events, neg2.runs), number(wilson(neg2.events, neg2.runs).low),
                              number(wilson(neg2.events, neg2.runs).high), pos.runs, pos.events,
                              rate(pos.events, pos.runs), number(wilson(pos.events, pos.runs).low),
                              number(wilson(pos.events, pos.runs).high), other.runs, other.events, row.model_events,
                              row.same_window, row.followed, row.fell, rate(row.fell, row.followed),
                              number(wilson(row.fell, row.followed).high), row.background ? 1 : 0,
                              row.specificity ? 1 : 0, row.sensitivity ? 1 : 0, row.commitment ? 1 : 0,
                              row.meets() ? 1 : 0, e == chosen ? 1 : 0);
    }
    std::ofstream largest = open_table(out / "largest_components.csv",
                                       "run,step,time,o_motifs,s,multiple,in_three,largest,largest_ring,largest_pbar2,"
                                       "largest_null_max,oriented_largest");
    for (const RunScan& scan : scans) {
        const std::string run = csv_field(scan.dir.string());
        for (const analysis::ComponentFrame& frame : scan.frames) {
            largest << std::format("{},{},{},{},{},{},{},{},{},{},{},{}\n", run, frame.step, number(frame.time),
                                   frame.o_motifs, number(frame.s), frame.multiple, frame.in_three, frame.largest,
                                   frame.largest_ring ? 1 : 0, number(frame.largest_pbar2),
                                   number(frame.largest_null_max), frame.oriented_largest);
        }
    }
    std::vector<std::string> operating_lines;
    if (!operating.empty()) {
        std::vector<OperatingView> views;
        for (std::size_t r = 0; r < scans.size(); ++r) {
            views.push_back({scans[r].dir.string(), scans[r].dg0, groups[r], r >= model.size() && r < first_control,
                             &scans[r].run, &outcomes[r]});
        }
        operating_lines = operating_tables(out, views, rows, options.order_bend_cost, rule);
    }

    if (!options.quiet) {
        std::array<std::size_t, analysis::kRunGroups> counts{};
        for (const analysis::RunGroup group : groups) {
            ++counts[static_cast<std::size_t>(group)];
        }
        print_line("endpoint family on O-O components: {} model runs ({}), {} matched-control runs ({}); {} shuffles "
                   "per frame; tables in {}",
                   model.size(), options.order_runs, controls.size(), options.order_negatives, options.order_shuffles,
                   out.string());
        print_line("  groups by sbar (the mean of s over {:.6g} tau0; s_iso = 1 / (1 + e^(dg0 + {:.6g}))): neg1 {}, "
                   "neg2 {}, pos {}, unclassified {}",
                   rule.s_window, options.order_bend_cost, counts[0], counts[1], counts[2], counts[3]);
        print_line("  {:>4} {:>6}  {:>9} {:>9} {:>9} {:>9}  criteria 1-4", "L", "Dt", "neg1", "neg2", "pos",
                   "fell");
        for (std::size_t e = 0; e < rows.size(); ++e) {
            const analysis::EndpointRow& row = rows[e];
            const auto count = [&row](analysis::RunGroup group) {
                const analysis::GroupCount& c = row.groups[static_cast<std::size_t>(group)];
                return std::format("{}/{}", c.events, c.runs);
            };
            print_line("  {:>4} {:>6}  {:>9} {:>9} {:>9} {:>9}  {}{}{}{}{}", row.size, row.persist,
                       count(analysis::RunGroup::kNegative1), count(analysis::RunGroup::kNegative2),
                       count(analysis::RunGroup::kPositive), std::format("{}/{}", row.fell, row.followed),
                       row.background ? '1' : '-', row.specificity ? '2' : '-', row.sensitivity ? '3' : '-',
                       row.commitment ? '4' : '-', e == chosen ? "  chosen" : row.meets() ? "  meets" : "");
        }
        if (chosen < rows.size()) {
            print_line("  chosen: E({}, {:.6g} tau0), the smallest L, then the smallest Dt, that meets all four",
                       rows[chosen].size, rows[chosen].persist);
        } else {
            print_line("  no endpoint meets all four criteria: record it, and discuss before any other package");
        }
        if (!operating.empty()) {
            print_line("  (the table above is rule v2 over every run, the {} operating runs ({}) included; criteria 1-3 "
                       "of rule v3 are its columns 1-3)",
                       operating.size(), options.order_operating);
            for (const std::string& line : operating_lines) {
                print_line("{}", line);
            }
        }
        for (const RunScan& scan : scans) {
            if (!scan.stop.empty()) {
                print_line("# {}: frames read up to {}", scan.dir.string(), scan.stop);
            }
        }
    }
    return 0;
}

}  // namespace mnemo::app

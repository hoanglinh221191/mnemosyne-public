// -order-thresholds: n_c, Q_c and Delta t_persist of order events from the runs of a control, by the rule of
// analysis/order_thresholds.hpp, which is fixed before any heldout run is read (docs/analysis.md, "Order events");
// then the control's false-alarm rate with them. Files in -out:
//   thresholds.in       the thresholds as arg-file lines, to pass with -a to -order-survival
//   thresholds.csv      the rule's numbers and the false-alarm check
//   largest_sizes.csv   frames after the quench by the size of their largest aligned cluster
//   windows.csv         every window at n_c, followed without a limit: run, start, duration, still open at the end
#include <algorithm>
#include <cmath>
#include <exception>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "analysis/clusters.hpp"
#include "analysis/order_events.hpp"
#include "analysis/order_thresholds.hpp"
#include "analysis/run_reader.hpp"
#include "analysis/survival.hpp"
#include "app/analyze_order.hpp"
#include "app/commands.hpp"
#include "core/output.hpp"
#include "core/version.hpp"
#include "exec/executor.hpp"

namespace mnemo::app {
namespace {

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr double kFalseAlarmLimit = 0.05;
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

// Frame times from the quench, as OrderEventTracker counts them: a frame up to rounding before it is at it.
std::optional<double> since_quench(double time, double quench) {
    const double since = time - quench;
    return since >= -1e-9 ? std::optional<double>(std::max(0.0, since)) : std::nullopt;
}

struct Survey {
    std::filesystem::path dir;
    double quench = 0.0;
    double contact = 0.0;
    double gap = kNan;            // the shortest interval between frames after the quench
    std::vector<double> lambdas;  // pass 2: lambda_max of every cluster of n_c or more O motifs
    analysis::ControlRun run;
};

// Pass 1: the largest aligned cluster of every frame after the quench.
void survey_sizes(Survey& survey, const cli::Options& options) {
    analysis::FrameStream frames(survey.dir / "traj.mnm");
    const analysis::RunInfo& info = frames.info();
    const analysis::ClusterParams params = cluster_params(options, info);
    survey.contact = params.contact;
    survey.quench = quench_time(options, info);
    std::optional<double> previous;
    while (const std::optional<io::Frame> frame = frames.next()) {
        const std::optional<double> since = since_quench(frame->time, survey.quench);
        if (!since) {
            continue;
        }
        const analysis::AlignedClusters clusters(info.topology, *frame, params);
        survey.run.largest.push_back(clusters.clusters().empty() ? 0 : clusters.clusters().front().size());
        if (previous && *since > *previous) {
            survey.gap = std::isnan(survey.gap) ? *since - *previous : std::min(survey.gap, *since - *previous);
        }
        previous = since;
        survey.run.last_frame = *since;
    }
}

// Pass 2: the windows at n_c, with an infinite Delta t_persist so that no event ends them, and the lambda of every
// cluster that large.
void survey_windows(Survey& survey, const cli::Options& options, std::size_t size) {
    analysis::FrameStream frames(survey.dir / "traj.mnm");
    const analysis::RunInfo& info = frames.info();
    const analysis::ClusterParams params = cluster_params(options, info);
    analysis::OrderEventTracker tracker({size, 0.0, std::numeric_limits<double>::infinity()}, survey.quench);
    while (const std::optional<io::Frame> frame = frames.next()) {
        const analysis::AlignedClusters clusters(info.topology, *frame, params);
        tracker.add(frame->step, frame->time, clusters.clusters());
        if (since_quench(frame->time, survey.quench)) {
            for (const analysis::AlignedCluster& cluster : clusters.clusters()) {
                if (cluster.size() < size) {
                    break;  // the largest come first
                }
                survey.lambdas.push_back(cluster.lambda);
            }
        }
    }
    survey.run.windows = tracker.windows();
}

// The smallest of the sorted values at or above `percent` % of them; NaN without values.
double at_rank(const std::vector<double>& sorted, std::size_t percent) {
    if (sorted.empty()) {
        return kNan;
    }
    return sorted[std::max<std::size_t>(1, (percent * sorted.size() + 99) / 100) - 1];
}

}  // namespace

int run_order_thresholds(const cli::Options& options) {
    const std::vector<std::filesystem::path> dirs = order_run_directories(options.order_runs);
    const std::filesystem::path out(options.out_dir);
    std::filesystem::create_directories(out);
    std::vector<Survey> surveys(dirs.size());
    for (std::size_t k = 0; k < dirs.size(); ++k) {
        surveys[k].dir = dirs[k];
    }
    // The runs are independent: whichever worker is free takes the next.
    exec::Executor executor(std::min(options.threads, dirs.size()));
    const auto each_run = [&](const auto& pass) {
        executor.for_each_dynamic(dirs.size(), [&](std::size_t k, std::size_t) {
            try {
                pass(surveys[k]);
            } catch (const std::exception& error) {
                throw std::runtime_error(std::format("{}: {}", dirs[k].string(), error.what()));
            }
        });
    };
    each_run([&](Survey& survey) { survey_sizes(survey, options); });
    for (const Survey& survey : surveys) {
        if (survey.contact != surveys.front().contact) {
            throw std::runtime_error(std::format("{} and {} give aligned contacts of {} and {} sigma (their "
                                                 "-link-r0): set -order-contact to compare them",
                                                 surveys.front().dir.string(), survey.dir.string(),
                                                 surveys.front().contact, survey.contact));
        }
    }
    const auto control = [&surveys] {
        std::vector<analysis::ControlRun> runs;
        for (const Survey& survey : surveys) {
            runs.push_back(survey.run);
        }
        return runs;
    };
    const std::size_t size = analysis::size_threshold(control());
    each_run([&](Survey& survey) { survey_windows(survey, options, size); });
    const std::vector<analysis::ControlRun> runs = control();
    const double persist = analysis::persist_threshold(runs);
    const analysis::FalseAlarms alarms = analysis::false_alarms(runs, persist, options.order_horizon);
    double gap = kNan;
    std::vector<double> lambdas;
    std::map<std::size_t, std::size_t> largest;
    std::size_t frames = 0;
    std::size_t windows = 0;
    std::size_t open_windows = 0;
    for (const Survey& survey : surveys) {
        if (!std::isnan(survey.gap)) {
            gap = std::isnan(gap) ? survey.gap : std::min(gap, survey.gap);
        }
        lambdas.insert(lambdas.end(), survey.lambdas.begin(), survey.lambdas.end());
        for (const std::size_t n : survey.run.largest) {
            ++largest[n];
        }
        frames += survey.run.largest.size();
        windows += survey.run.windows.size();
        for (const analysis::OrderEventTracker::WindowRecord& window : survey.run.windows) {
            open_windows += window.open ? 1 : 0;
        }
    }
    std::sort(lambdas.begin(), lambdas.end());
    std::vector<double> sizes;
    for (const auto& [n, count] : largest) {
        sizes.insert(sizes.end(), count, static_cast<double>(n));
    }
    const double needed = analysis::persist_for_rate(runs, persist, gap, kFalseAlarmLimit, options.order_horizon);
    const analysis::ProportionInterval wilson = analysis::wilson_interval(alarms.events, alarms.runs, kNormal975);
    const double rate = alarms.runs > 0 ? static_cast<double>(alarms.events) / static_cast<double>(alarms.runs) : kNan;
    const bool passed = alarms.runs > 0 && rate <= kFalseAlarmLimit;
    const double contact = surveys.front().contact;

    {
        std::ofstream file(out / "thresholds.in");
        if (!file) {
            throw std::runtime_error(std::format("cannot write {}", (out / "thresholds.in").string()));
        }
        file << std::format("# MNEMOSYNE {} -order-thresholds of {}: {} control runs, {} frames after the quench\n",
                            kVersion, options.order_runs, runs.size(), frames);
        file << std::format("# n_c = 1 + the 99 % size of the frames' largest aligned clusters ({}); Q_c = 0;\n",
                            at_rank(sizes, 99));
        file << std::format("# Delta t_persist = the 99 % duration of the {} windows at n_c\n", windows);
        file << std::format("# false alarms by T_obs = {:.6g} tau0: {} of {} runs ({}); 5 % or less from Delta t_persist "
                            "= {:.6g}\n",
                            alarms.t_obs, alarms.events, alarms.runs, passed ? "pass" : "above 5 %", needed);
        file << std::format("-order-size={}\n-order-q=0\n-order-persist={:.17g}\n-order-contact={:.17g}\n"
                            "-order-angle={:.17g}\n",
                            size, persist, contact, options.order_angle);
        if (!std::isnan(options.order_quench)) {
            file << std::format("-order-quench={:.17g}\n", options.order_quench);
        }
        if (options.order_horizon > 0.0) {
            file << std::format("-order-horizon={:.17g}\n", options.order_horizon);
        }
    }
    std::ofstream table = open_table(out / "thresholds.csv",
                                     "runs,frames,largest_q99,size,q,windows,open_windows,persist,t_obs,"
                                     "false_alarm_runs,false_alarms,false_alarm_rate,wilson_low,wilson_high,check,"
                                     "persist_for_5pct,large_clusters,lambda_q05,lambda_q50,contact,angle");
    table << std::format("{},{},{},{},0,{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}\n", runs.size(), frames,
                         number(at_rank(sizes, 99)), size, windows, open_windows, number(persist), number(alarms.t_obs),
                         alarms.runs, alarms.events, number(rate), number(wilson.low), number(wilson.high),
                         passed ? "pass" : "fail", number(needed), lambdas.size(), number(at_rank(lambdas, 5)),
                         number(at_rank(lambdas, 50)), number(contact), number(options.order_angle));
    std::ofstream histogram = open_table(out / "largest_sizes.csv", "size,frames");
    for (const auto& [n, count] : largest) {
        histogram << std::format("{},{}\n", n, count);
    }
    std::ofstream list = open_table(out / "windows.csv", "run,start_step,start,duration,open,start_size,start_lambda");
    for (const Survey& survey : surveys) {
        for (const analysis::OrderEventTracker::WindowRecord& window : survey.run.windows) {
            list << std::format("{},{},{},{},{},{},{}\n", csv_field(survey.dir.string()), window.start_step,
                                number(window.start), number(window.last - window.start), window.open ? 1 : 0,
                                window.start_size, number(window.start_lambda));
        }
    }

    if (!options.quiet) {
        print_line("order thresholds from {} control runs ({}), {} frames after the quench; contacts within {:.4g} "
                   "sigma and {:.4g} degrees; tables in {}",
                   runs.size(), options.order_runs, frames, contact, options.order_angle, out.string());
        print_line("  n_c = {}: 99 % of the frames' largest aligned clusters hold at most {} O motifs", size,
                   at_rank(sizes, 99));
        print_line("  Q_c = 0; lambda of the {} clusters of n_c or more O motifs: 5 % at or below {:.4g}, median {:.4g}",
                   lambdas.size(), at_rank(lambdas, 5), at_rank(lambdas, 50));
        print_line("  Delta t_persist = {:.6g} tau0: 99 % of the {} windows at n_c lasted at most that ({} still open at "
                   "the last frame)",
                   persist, windows, open_windows);
        print_line("  false alarms on these runs by T_obs = {:.6g} tau0: {} of {} (Wilson 95 % {:.3g}-{:.3g}): {}",
                   alarms.t_obs, alarms.events, alarms.runs, wilson.low, wilson.high,
                   passed ? "pass, 5 % or less"
                          : std::format("ABOVE 5 %; Delta t_persist = {:.6g} tau0 would keep it at 5 % or less", needed));
        print_line("  thresholds in {}: pass them with -a to -order-survival", (out / "thresholds.in").string());
    }
    return 0;
}

}  // namespace mnemo::app

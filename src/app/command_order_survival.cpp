// -order-survival: the order events of a set of replicas, found in their trajectories with the thresholds given,
// and the survival of T_order (docs/analysis.md, "Order events"), as CSV files in -out:
//   order_events.csv    per run: T_order or the censoring time, from the quench
//   order_survival.csv  the Kaplan-Meier S(t), one row per time with an event or a censoring
//   order_summary.csv   P(T_order <= T_obs) and the restricted mean to T_obs, with intervals over the runs
#include <algorithm>
#include <cmath>
#include <exception>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "analysis/clusters.hpp"
#include "analysis/components.hpp"
#include "analysis/order_events.hpp"
#include "analysis/run_reader.hpp"
#include "analysis/survival.hpp"
#include "app/analyze_components.hpp"
#include "app/analyze_order.hpp"
#include "app/commands.hpp"
#include "core/output.hpp"
#include "exec/executor.hpp"

namespace mnemo::app {
namespace {

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr std::size_t kResamples = 2000;
constexpr double kLevel = 0.95;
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

struct RunEvent {
    std::filesystem::path dir;
    analysis::OrderEvent event;
    double quench = 0.0;
    double contact = 0.0;
    std::string stop;  // why the frames ended early, if they did
};

RunEvent order_event_of_run(const std::filesystem::path& dir, const cli::Options& options) {
    analysis::FrameStream frames(dir / "traj.mnm");
    const analysis::RunInfo& info = frames.info();
    RunEvent run;
    run.dir = dir;
    const bool components = options.order_object == cli::OrderObject::kComponent;
    const analysis::ClusterParams params = cluster_params(options, info);
    run.contact = components ? 0.0 : params.contact;  // O-O components have no contact distance
    run.quench = quench_time(options, info);
    analysis::OrderEventTracker tracker(order_thresholds(options), run.quench);
    while (const std::optional<io::Frame> frame = frames.next()) {
        if (tracker.found()) {
            tracker.add(frame->step, frame->time, {});  // only the frames count now
            continue;
        }
        if (components) {
            const analysis::OComponents found(info.topology, *frame, options.order_shuffles, frame->step);
            tracker.add_objects(frame->step, frame->time, oriented_components(found, options.order_size));
            continue;
        }
        const analysis::AlignedClusters clusters(info.topology, *frame, params);
        tracker.add(frame->step, frame->time, clusters.clusters());
    }
    run.event = tracker.result();
    run.stop = frames.stop_reason();
    return run;
}

// A run tells something about T_order when it has frames after the quench and, without an event, lasts at least
// Delta t_persist after it.
bool usable(const analysis::OrderEvent& event) noexcept {
    return event.frames > 0 && (event.found || event.time >= 0.0);
}

}  // namespace

int run_order_survival(const cli::Options& options) {
    const std::vector<std::filesystem::path> dirs = order_run_directories(options.order_runs);
    const std::filesystem::path out(options.out_dir);
    std::filesystem::create_directories(out);

    // The replicas are independent: whichever worker is free takes the next.
    std::vector<RunEvent> runs(dirs.size());
    exec::Executor executor(std::min(options.threads, dirs.size()));
    executor.for_each_dynamic(dirs.size(), [&](std::size_t k, std::size_t) {
        try {
            runs[k] = order_event_of_run(dirs[k], options);
        } catch (const std::exception& error) {
            throw std::runtime_error(std::format("{}: {}", dirs[k].string(), error.what()));
        }
    });
    for (const RunEvent& run : runs) {
        if (run.contact != runs.front().contact) {
            throw std::runtime_error(std::format("{} and {} give aligned contacts of {} and {} sigma (their "
                                                 "-link-r0): set -order-contact to compare them",
                                                 runs.front().dir.string(), run.dir.string(), runs.front().contact,
                                                 run.contact));
        }
    }

    // T_obs: by default the shortest follow-up, t_end - Delta t_persist from the quench, over the runs, events or
    // not, so that it is fixed by the protocol rather than by the outcomes.
    const analysis::OrderThresholds thresholds = order_thresholds(options);
    std::vector<analysis::SurvivalTime> times;
    double shortest = std::numeric_limits<double>::infinity();
    double longest = 0.0;
    std::size_t events = 0;
    for (const RunEvent& run : runs) {
        if (usable(run.event)) {
            times.push_back({run.event.time, run.event.found});
            const double follow_up = std::max(0.0, run.event.last_frame - thresholds.persist);
            shortest = std::min(shortest, follow_up);
            longest = std::max(longest, follow_up);
            events += run.event.found ? 1 : 0;
        }
    }
    if (times.empty()) {
        throw std::runtime_error("no run lasts Delta t_persist after its quench");
    }
    const double horizon = options.order_horizon > 0.0 ? options.order_horizon : shortest;
    const std::vector<analysis::SurvivalStep> steps = analysis::kaplan_meier(times);
    const double probability = 1.0 - analysis::survival_at(steps, horizon);
    const double mean = analysis::restricted_mean(steps, horizon);
    const analysis::SurvivalIntervals intervals =
        analysis::bootstrap_survival(times, horizon, kResamples, kLevel, options.seed);
    // When no run is censored before T_obs, P is a plain proportion of the runs. The Wilson interval is then the
    // one to read with few runs: the bootstrap one collapses to a point when every run agrees.
    bool followed = true;
    std::size_t by_horizon = 0;
    for (const analysis::SurvivalTime& time : times) {
        if (time.event) {
            by_horizon += time.time <= horizon ? 1 : 0;
        } else if (time.time < horizon) {
            followed = false;
        }
    }
    const analysis::ProportionInterval wilson =
        followed ? analysis::wilson_interval(by_horizon, times.size(), kNormal975) : analysis::ProportionInterval{kNan, kNan};

    // With O-O components the order measure of a window's first object is its Pbar2, and no contact applies.
    const bool components = options.order_object == cli::OrderObject::kComponent;
    std::ofstream table = open_table(out / "order_events.csv",
                                     components ? "run,status,t_order,quench_time,start_step,confirmed,start_size,"
                                                  "start_pbar2,frames,first_frame,last_frame,follow_up"
                                                : "run,status,t_order,quench_time,start_step,confirmed,start_size,"
                                                  "start_lambda,frames,first_frame,last_frame,follow_up");
    for (const RunEvent& run : runs) {
        const analysis::OrderEvent& event = run.event;
        const char* status = event.found ? "event" : event.frames == 0 ? "no_frames" : usable(event) ? "censored" : "short";
        table << std::format("{},{},{},{},{},{},{},{},{},{},{},{}\n", csv_field(run.dir.string()), status,
                             number(event.time), number(run.quench),
                             event.found ? std::to_string(event.start_step) : std::string("nan"), number(event.confirmed),
                             event.start_size, number(event.start_lambda), event.frames, number(event.first_frame),
                             number(event.last_frame), number(event.last_frame - thresholds.persist));
    }
    std::ofstream survival = open_table(out / "order_survival.csv", "time,at_risk,events,censored,survival");
    for (const analysis::SurvivalStep& step : steps) {
        survival << std::format("{},{},{},{},{}\n", number(step.time), step.at_risk, step.events, step.censored,
                                number(step.survival));
    }
    const analysis::ClusterParams params{runs.front().contact, options.order_angle};
    // The columns from persist on, the same for both objects.
    const std::string tail = std::format("{},{},{},{},{},{},{},{},{},{},{},{}", number(thresholds.persist),
                                         number(horizon), number(probability), number(intervals.probability_low),
                                         number(intervals.probability_high), number(wilson.low), number(wilson.high),
                                         number(mean), number(intervals.mean_low), number(intervals.mean_high),
                                         kResamples, options.seed);
    if (components) {
        std::ofstream summary = open_table(out / "order_summary.csv",
                                           "runs,used,events,censored,object,shuffles,size,persist,horizon,probability,"
                                           "probability_low,probability_high,wilson_low,wilson_high,restricted_mean,"
                                           "restricted_mean_low,restricted_mean_high,resamples,seed");
        summary << std::format("{},{},{},{},component,{},{},{}\n", runs.size(), times.size(), events,
                               times.size() - events, options.order_shuffles, thresholds.size, tail);
    } else {
        std::ofstream summary = open_table(out / "order_summary.csv",
                                           "runs,used,events,censored,contact,angle,size,q,persist,horizon,probability,"
                                           "probability_low,probability_high,wilson_low,wilson_high,restricted_mean,"
                                           "restricted_mean_low,restricted_mean_high,resamples,seed");
        summary << std::format("{},{},{},{},{},{},{},{},{}\n", runs.size(), times.size(), events, times.size() - events,
                               number(params.contact), number(params.angle), thresholds.size,
                               number(thresholds.lambda), tail);
    }

    if (!options.quiet) {
        print_line("order events of {} runs ({}), in {}: {} events, {} censored, {} left out (no frame after the "
                   "quench, or shorter than Delta t_persist after it)",
                   runs.size(), options.order_runs, out.string(), events, times.size() - events,
                   runs.size() - times.size());
        if (components) {
            print_line("  O-O components of at least {} motifs with Pbar2 above the largest of {} shuffles, kept for "
                       "Delta t_persist {:.6g} tau0",
                       thresholds.size, options.order_shuffles, thresholds.persist);
        } else {
            print_line("  n_c {}, Q_c {:.4g}, Delta t_persist {:.6g} tau0; contacts within {:.4g} sigma and {:.4g} "
                       "degrees",
                       thresholds.size, thresholds.lambda, thresholds.persist, params.contact, params.angle);
        }
        std::string wilson_text;
        if (followed) {
            wilson_text = std::format("; Wilson {:.3g}-{:.3g}", wilson.low, wilson.high);
        }
        print_line("  P(T_order <= {:.6g} tau0) = {:.4g} (95 % bootstrap over the runs {:.3g}-{:.3g}{}); restricted mean "
                   "to it {:.6g} tau0 ({:.6g}-{:.6g})",
                   horizon, probability, intervals.probability_low, intervals.probability_high, wilson_text, mean,
                   intervals.mean_low, intervals.mean_high);
        if (horizon > longest) {
            print_line("# T_obs lies beyond the longest follow-up, {:.6g} tau0: S(t) is only held at its last value "
                       "past it", longest);
        }
        for (const RunEvent& run : runs) {
            if (!run.stop.empty()) {
                print_line("# {}: frames read up to {}", run.dir.string(), run.stop);
            }
        }
    }
    return 0;
}

}  // namespace mnemo::app

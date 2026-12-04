#include "app/analyze_order.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace mnemo::app {
namespace {

std::ofstream open_table(const std::filesystem::path& path, std::string_view header) {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error(std::format("cannot write {}", path.string()));
    }
    out << header << '\n';
    return out;
}

std::string number(double value) { return std::isnan(value) ? std::string("nan") : std::format("{:.10g}", value); }

}  // namespace

analysis::ClusterParams cluster_params(const cli::Options& options, const analysis::RunInfo& info) {
    return {options.order_contact > 0.0 ? options.order_contact : info.options.stickers.link_r0, options.order_angle};
}

analysis::OrderThresholds order_thresholds(const cli::Options& options) noexcept {
    return {options.order_size, options.order_q, options.order_persist};
}

double quench_time(const cli::Options& options, const analysis::RunInfo& info) noexcept {
    return std::isnan(options.order_quench) ? info.run_start_time : options.order_quench;
}

std::string wrap_text(std::uint8_t wraps) {
    std::string text;
    for (std::size_t axis = 0; axis < 3; ++axis) {
        if (((wraps >> axis) & 1U) != 0) {
            text += "xyz"[axis];
        }
    }
    return text.empty() ? std::string("none") : text;
}

std::vector<std::filesystem::path> order_run_directories(const std::filesystem::path& source) {
    std::vector<std::filesystem::path> runs;
    if (std::filesystem::is_directory(source)) {
        for (const std::filesystem::directory_entry& entry : std::filesystem::directory_iterator(source)) {
            if (entry.is_directory() && std::filesystem::exists(entry.path() / "traj.mnm")) {
                runs.push_back(entry.path());
            }
        }
        std::sort(runs.begin(), runs.end());
        if (runs.empty() && std::filesystem::exists(source / "traj.mnm")) {
            runs.push_back(source);
        }
        if (runs.empty()) {
            throw std::runtime_error(std::format("{} holds no run: no traj.mnm in it or in a subdirectory", source.string()));
        }
        return runs;
    }
    std::ifstream in(source);
    if (!in) {
        throw std::runtime_error(std::format("cannot read {}", source.string()));
    }
    constexpr std::string_view kWhitespace = " \t\r\n\v\f";
    for (std::string line; std::getline(in, line);) {
        std::string_view text = line;
        if (const std::size_t hash = text.find('#'); hash != std::string_view::npos) {
            text = text.substr(0, hash);
        }
        const std::size_t first = text.find_first_not_of(kWhitespace);
        if (first != std::string_view::npos) {
            text = text.substr(first, text.find_last_not_of(kWhitespace) - first + 1);
            const std::filesystem::path path{std::string(text)};
            runs.push_back(path.is_absolute() ? path : source.parent_path() / path);
        }
    }
    if (runs.empty()) {
        throw std::runtime_error(std::format("{} lists no run", source.string()));
    }
    return runs;
}

std::string csv_field(const std::string& text) {
    if (text.find_first_of(",\"\r\n") == std::string::npos) {
        return text;
    }
    std::string quoted = "\"";
    for (const char c : text) {
        quoted += c;
        if (c == '"') {
            quoted += '"';
        }
    }
    return quoted + '"';
}

OrderTables::OrderTables(const std::filesystem::path& out, const analysis::RunInfo& info, const cli::Options& options)
    : out_(out),
      info_(info),
      params_(cluster_params(options, info)),
      thresholds_(options.order_object == cli::OrderObject::kAligned ? order_thresholds(options)
                                                                      : analysis::OrderThresholds{}),
      quench_(quench_time(options, info)),
      shuffles_(options.order_shuffles),
      tracker_(thresholds_, quench_),
      frames_(open_table(out / "clusters.csv",
                         "step,time,o_motifs,clusters,largest,largest_lambda,largest_chains,largest_bonds,"
                         "largest_wraps,qualifying,null_mean_largest,null_q95,null_q99,null_qualifying")),
      list_(open_table(out / "cluster_list.csv", "step,time,size,lambda,chains,bonds,wraps")),
      aligned_events_(options.order_object == cli::OrderObject::kAligned) {}

void OrderTables::add(const io::Frame& frame) {
    const analysis::AlignedClusters clusters(info_.topology, frame, params_);
    const std::vector<analysis::AlignedCluster>& list = clusters.clusters();
    const analysis::ShuffleNull null = clusters.shuffled(shuffles_, frame.step, thresholds_.size, thresholds_.lambda);
    std::size_t multiple = 0;
    std::size_t qualifying = 0;
    for (const analysis::AlignedCluster& cluster : list) {
        if (cluster.size() < 2) {
            break;  // the largest come first
        }
        ++multiple;
        if (thresholds_.size > 0 && cluster.size() >= thresholds_.size && cluster.lambda >= thresholds_.lambda) {
            ++qualifying;
        }
        list_ << std::format("{},{},{},{},{},{},{}\n", frame.step, number(frame.time), cluster.size(),
                             number(cluster.lambda), cluster.chains, cluster.bonds, wrap_text(cluster.wraps));
    }
    const analysis::AlignedCluster none;
    const analysis::AlignedCluster& largest = list.empty() ? none : list.front();
    frames_ << std::format("{},{},{},{},{},{},{},{},{},{},{},{},{},{}\n", frame.step, number(frame.time),
                           clusters.o_motifs(), multiple, largest.size(),
                           number(list.empty() ? std::numeric_limits<double>::quiet_NaN() : largest.lambda),
                           largest.chains, largest.bonds, wrap_text(largest.wraps),
                           thresholds_.size > 0 ? std::to_string(qualifying) : std::string("nan"),
                           number(null.mean_largest), number(null.q95), number(null.q99), number(null.qualifying));
    tracker_.add(frame.step, frame.time, list);
    ++frame_count_;
    if (shuffles_ > 0 && static_cast<double>(largest.size()) > null.q99) {
        ++above_null_;
    }
    if (largest.size() > largest_) {
        largest_ = largest.size();
        largest_time_ = frame.time;
    }
}

std::string OrderTables::finish() {
    frames_.flush();
    list_.flush();
    std::string text = std::format("aligned clusters (stickers within {:.4g} sigma, directions within {:.4g} degrees) "
                                   "in {} frames: the largest of {} O motifs (t {:.6g})",
                                   params_.contact, params_.angle, frame_count_, largest_, largest_time_);
    if (shuffles_ > 0) {
        text += std::format(", above the 99 % size of {} shuffles of the directions in {} frames", shuffles_,
                            above_null_);
    }
    if (!aligned_events_) {
        return text;  // the order event is that of the O-O components
    }
    if (thresholds_.size == 0) {
        return text + "; no order event sought (-order-size, -order-q and -order-persist come from a control, "
                      "docs/analysis.md)";
    }
    const analysis::OrderEvent event = tracker_.result();
    std::ofstream table = open_table(out_ / "order_event.csv",
                                     "quench_time,contact,angle,size,q,persist,status,t_order,start_step,confirmed,"
                                     "start_size,start_lambda,frames,first_frame,last_frame");
    const char* status = event.found ? "event" : event.frames > 0 ? "censored" : "no_frames";
    table << std::format("{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}\n", number(quench_), number(params_.contact),
                         number(params_.angle), thresholds_.size, number(thresholds_.lambda),
                         number(thresholds_.persist), status, number(event.time),
                         event.found ? std::to_string(event.start_step) : std::string("nan"), number(event.confirmed),
                         event.start_size, number(event.start_lambda), event.frames, number(event.first_frame),
                         number(event.last_frame));
    const std::string rule = std::format("n_c {}, Q_c {:.4g}, Delta t_persist {:.6g} tau0, from the quench at {:.6g}",
                                         thresholds_.size, thresholds_.lambda, thresholds_.persist, quench_);
    if (event.found) {
        return text + std::format("; order event ({}): T_order {:.6g} tau0, a cluster of {} O motifs (lambda {:.4g}) "
                                  "kept until {:.6g}",
                                  rule, event.time, event.start_size, event.start_lambda, event.confirmed);
    }
    if (event.frames == 0) {
        return text + std::format("; order event ({}): no frame at or after the quench", rule);
    }
    if (event.time < 0.0) {
        return text + std::format("; order event ({}): none, and the run after the quench is shorter than "
                                  "Delta t_persist", rule);
    }
    return text + std::format("; order event ({}): none, censored at {:.6g} tau0", rule, event.time);
}

}  // namespace mnemo::app

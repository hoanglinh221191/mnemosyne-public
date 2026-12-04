#include "app/analyze_components.hpp"

#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>
#include <string_view>

#include "app/analyze_order.hpp"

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

std::vector<analysis::TrackedObject> oriented_components(const analysis::OComponents& found, std::size_t size) {
    std::vector<analysis::TrackedObject> objects;
    for (const analysis::OComponent& component : found.components()) {
        if (size == 0 || component.size() < size) {
            break;  // the largest come first
        }
        if (component.oriented()) {
            objects.push_back({&component.members, component.pbar2});
        }
    }
    return objects;
}

ComponentTables::ComponentTables(const std::filesystem::path& out, const analysis::RunInfo& info,
                                 const cli::Options& options)
    : out_(out),
      info_(info),
      thresholds_{options.order_size, 0.0, options.order_persist},
      quench_(quench_time(options, info)),
      shuffles_(options.order_shuffles),
      tracker_(thresholds_, quench_),
      frames_(open_table(out / "components.csv",
                         "step,time,o_motifs,components,largest,largest_ring,largest_edges,largest_chains,"
                         "largest_pbar2,largest_null_max,largest_oriented,oriented_largest,qualifying")),
      list_(open_table(out / "component_list.csv", "step,time,size,ring,edges,chains,pbar2,null_max,oriented")) {}

void ComponentTables::add(const io::Frame& frame) {
    const analysis::OComponents found(info_.topology, frame, shuffles_, frame.step);
    const std::vector<analysis::OComponent>& list = found.components();
    std::size_t multiple = 0;
    std::size_t oriented_largest = 0;
    for (const analysis::OComponent& component : list) {
        if (component.oriented() && component.size() > oriented_largest) {
            oriented_largest = component.size();
        }
        if (component.size() < 2) {
            continue;
        }
        ++multiple;
        list_ << std::format("{},{},{},{},{},{},{},{},{}\n", frame.step, number(frame.time), component.size(),
                             component.ring() ? 1 : 0, component.edges, component.chains, number(component.pbar2),
                             number(component.null_max), component.oriented() ? 1 : 0);
    }
    const std::vector<analysis::TrackedObject> qualifying = oriented_components(found, thresholds_.size);
    const analysis::OComponent none;
    const analysis::OComponent& largest = list.empty() ? none : list.front();
    frames_ << std::format("{},{},{},{},{},{},{},{},{},{},{},{},{}\n", frame.step, number(frame.time),
                           found.o_motifs(), multiple, largest.size(), largest.ring() ? 1 : 0, largest.edges,
                           largest.chains, number(largest.pbar2), number(largest.null_max),
                           largest.oriented() ? 1 : 0, oriented_largest,
                           thresholds_.size > 0 ? std::to_string(qualifying.size()) : std::string("nan"));
    tracker_.add_objects(frame.step, frame.time, qualifying);
    ++frame_count_;
    oriented_frames_ += largest.oriented() ? 1 : 0;
    if (largest.size() > largest_) {
        largest_ = largest.size();
        largest_time_ = frame.time;
    }
}

std::string ComponentTables::finish() {
    frames_.flush();
    list_.flush();
    std::string text = std::format("O-O components in {} frames: the largest of {} motifs (t {:.6g}); the largest "
                                   "passes the orientation test ({} shuffles) in {} frames",
                                   frame_count_, largest_, largest_time_, shuffles_, oriented_frames_);
    if (thresholds_.size == 0) {
        return text + "; no order event sought (-order-size and -order-persist give the endpoint, docs/analysis.md)";
    }
    const analysis::OrderEvent event = tracker_.result();
    std::ofstream table = open_table(out_ / "order_event.csv",
                                     "quench_time,object,shuffles,size,persist,status,t_order,start_step,confirmed,"
                                     "start_size,start_pbar2,frames,first_frame,last_frame");
    const char* status = event.found ? "event" : event.frames > 0 ? "censored" : "no_frames";
    table << std::format("{},component,{},{},{},{},{},{},{},{},{},{},{},{}\n", number(quench_), shuffles_,
                         thresholds_.size, number(thresholds_.persist), status, number(event.time),
                         event.found ? std::to_string(event.start_step) : std::string("nan"), number(event.confirmed),
                         event.start_size, number(event.start_lambda), event.frames, number(event.first_frame),
                         number(event.last_frame));
    const std::string rule = std::format("O-O components of at least {} motifs with Pbar2 above the null, kept for "
                                         "{:.6g} tau0, from the quench at {:.6g}",
                                         thresholds_.size, thresholds_.persist, quench_);
    if (event.found) {
        return text + std::format("; order event ({}): T_order {:.6g} tau0, a component of {} motifs (Pbar2 {:.4g}) "
                                  "kept until {:.6g}",
                                  rule, event.time, event.start_size, event.start_lambda, event.confirmed);
    }
    if (event.frames == 0) {
        return text + std::format("; order event ({}): no frame at or after the quench", rule);
    }
    if (event.time < 0.0) {
        return text + std::format("; order event ({}): none, and the run after the quench is shorter than that", rule);
    }
    return text + std::format("; order event ({}): none, censored at {:.6g} tau0", rule, event.time);
}

}  // namespace mnemo::app

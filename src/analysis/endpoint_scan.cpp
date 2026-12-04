#include "analysis/endpoint_scan.hpp"

#include <algorithm>
#include <stdexcept>

namespace mnemo::analysis {
namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();

}  // namespace

EndpointScan::EndpointScan(std::span<const std::size_t> sizes, std::size_t shuffles, double quench)
    : sizes_(sizes.begin(), sizes.end()),
      shuffles_(shuffles),
      quench_(quench),
      birth_({kBirthSize, 0.0, kInfinity}, quench) {
    if (sizes_.empty() || !std::is_sorted(sizes_.begin(), sizes_.end()) || sizes_.front() < kBirthSize) {
        throw std::invalid_argument("the sizes of the endpoint family must be ascending and at least 3");
    }
    if (shuffles_ == 0) {
        throw std::invalid_argument("the orientation test of O-O components needs at least one shuffle");
    }
    for (const std::size_t size : sizes_) {
        trackers_.emplace_back(OrderThresholds{size, 0.0, kInfinity}, quench);
    }
    births_.resize(sizes_.size());
}

std::optional<ComponentFrame> EndpointScan::add(const model::Topology& topology, const io::Frame& frame) {
    if (!lasted(frame.time - quench_, 0.0)) {
        return std::nullopt;  // before the quench, as the trackers count frames
    }
    const OComponents found(topology, frame, shuffles_, frame.step);
    const std::vector<OComponent>& list = found.components();
    ComponentFrame row;
    row.step = frame.step;
    row.time = std::max(0.0, frame.time - quench_);
    row.o_motifs = found.o_motifs();
    row.s = topology.motif_count() > 0
                ? static_cast<double>(row.o_motifs) / static_cast<double>(topology.motif_count())
                : 0.0;
    for (const OComponent& component : list) {
        row.multiple += component.size() >= 2 ? 1 : 0;
        row.in_three += component.size() >= 3 ? component.size() : 0;
        if (component.oriented()) {
            row.oriented_largest = std::max(row.oriented_largest, component.size());
        }
    }
    if (!list.empty()) {
        row.largest = list.front().size();
        row.largest_ring = list.front().ring();
        row.largest_pbar2 = list.front().pbar2;
        row.largest_null_max = list.front().null_max;
    }

    // The components of kBirthSize or more come first in the list, the largest first, as the trackers want them.
    std::vector<TrackedObject> objects;
    std::size_t prefix = 0;
    for (; prefix < list.size() && list[prefix].size() >= kBirthSize; ++prefix) {
        objects.push_back({&list[prefix].members, list[prefix].pbar2});
    }
    birth_.add_objects(frame.step, frame.time, objects);
    const std::vector<OrderEventTracker::Owner>& birth_of = birth_.owners();  // by index in the list
    std::vector<std::size_t> picked;  // the list index of each object of a tracker of the family
    for (std::size_t i = 0; i < sizes_.size(); ++i) {
        objects.clear();
        picked.clear();
        for (std::size_t c = 0; c < prefix && list[c].size() >= sizes_[i]; ++c) {
            if (list[c].oriented()) {
                objects.push_back({&list[c].members, list[c].pbar2});
                picked.push_back(c);
            }
        }
        OrderEventTracker& tracker = trackers_[i];
        const std::size_t before = tracker.opened();
        tracker.add_objects(frame.step, frame.time, objects);
        // A window opened in this frame is born with the window at kBirthSize that holds its component now.
        std::vector<double>& births = births_[i];
        births.resize(tracker.opened(), ComponentFrame::kNan);
        const std::vector<OrderEventTracker::Owner>& owners = tracker.owners();
        for (std::size_t k = 0; k < owners.size(); ++k) {
            if (owners[k].window >= before) {
                births[owners[k].window] = birth_of[picked[k]].start;
            }
        }
    }
    times_.push_back(row.time);
    largest_.push_back(row.largest);
    s_.push_back(row.s);
    return row;
}

FamilyRun EndpointScan::run(bool control, double s_iso) const {
    FamilyRun run;
    run.control = control;
    run.s_iso = s_iso;
    run.times = times_;
    run.largest = largest_;
    run.s = s_;
    for (std::size_t i = 0; i < sizes_.size(); ++i) {
        run.windows.push_back(trackers_[i].windows());
        run.births.push_back(births_[i]);
    }
    return run;
}

}  // namespace mnemo::analysis

#include "analysis/order_events.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace mnemo::analysis {
namespace {

constexpr std::uint32_t kNone = std::numeric_limits<std::uint32_t>::max();
constexpr std::size_t kNoWindow = std::numeric_limits<std::size_t>::max();

// value >= bound but for the last bits: frame times are run_start_time + steps dt, so a time meant to equal a
// bound (the quench, a whole Delta t_persist) can miss it by rounding. An infinite bound is never reached.
bool at_least(double value, double bound) noexcept {
    return std::isfinite(bound) ? value >= bound - 1e-9 * std::max(1.0, std::abs(bound)) : false;
}

}  // namespace

bool lasted(double duration, double persist) noexcept { return at_least(duration, persist); }

OrderEventTracker::OrderEventTracker(const OrderThresholds& thresholds, double quench_time) noexcept
    : thresholds_(thresholds), quench_(quench_time) {}

void OrderEventTracker::add(std::uint64_t step, double time, const std::vector<AlignedCluster>& clusters) {
    std::vector<TrackedObject> qualifying;
    for (const AlignedCluster& cluster : clusters) {
        if (thresholds_.size > 0 && cluster.size() >= thresholds_.size && cluster.lambda >= thresholds_.lambda) {
            qualifying.push_back({&cluster.members, cluster.lambda});
        }
    }
    add_objects(step, time, qualifying);
}

void OrderEventTracker::add_objects(std::uint64_t step, double time, std::span<const TrackedObject> qualifying) {
    owners_.clear();
    if (!at_least(time - quench_, 0.0)) {
        return;
    }
    const double since = std::max(0.0, time - quench_);
    if (event_.frames == 0) {
        event_.first_frame = since;
    }
    ++event_.frames;
    event_.last_frame = since;
    if (event_.found || thresholds_.size == 0) {
        return;
    }

    std::uint32_t top = 0;  // the largest motif in a qualifying object
    for (const TrackedObject& object : qualifying) {
        top = std::max(top, object.members->back());
    }
    std::vector<std::uint32_t> label(qualifying.empty() ? 0 : std::size_t{top} + 1, kNone);
    for (std::size_t c = 0; c < qualifying.size(); ++c) {
        for (const std::uint32_t m : *qualifying[c].members) {
            label[m] = static_cast<std::uint32_t>(c);
        }
    }

    // Each open window goes on with the qualifying object that keeps the most of its members (ties to the one
    // listed first: the largest), if that is at least half of them.
    std::vector<std::size_t> kept(qualifying.size(), 0);
    std::vector<std::uint8_t> taken(qualifying.size(), 0);
    owners_.resize(qualifying.size());
    std::vector<Window> next;
    for (Window& window : open_) {
        std::fill(kept.begin(), kept.end(), 0);
        for (const std::uint32_t m : window.members) {
            if (m < label.size() && label[m] != kNone) {
                ++kept[label[m]];
            }
        }
        std::size_t best = kNoWindow;
        for (std::size_t c = 0; c < qualifying.size(); ++c) {
            if (kept[c] > 0 && (best == kNoWindow || kept[c] > kept[best])) {
                best = c;
            }
        }
        if (best == kNoWindow || 2 * kept[best] < window.members.size()) {
            ended_.push_back({window.start_step, window.start, window.last, window.start_size, window.start_lambda,
                              false, window.id});
            continue;
        }
        if (taken[best] != 0) {
            continue;  // an earlier window goes on with the same object
        }
        taken[best] = 1;
        owners_[best] = {window.id, window.start};
        window.last = since;
        window.members = *qualifying[best].members;
        next.push_back(std::move(window));
    }
    for (std::size_t c = 0; c < qualifying.size(); ++c) {
        if (taken[c] == 0) {
            owners_[c] = {next_id_, since};
            next.push_back({step, since, since, qualifying[c].members->size(), qualifying[c].order, next_id_++,
                            *qualifying[c].members});
        }
    }
    // Windows that go on keep their order and new ones start now, so the first is the oldest: if any window has
    // lasted Delta t_persist, it has.
    open_ = std::move(next);
    if (!open_.empty() && lasted(since - open_.front().start, thresholds_.persist)) {
        const Window& window = open_.front();
        event_.found = true;
        event_.time = window.start;
        event_.start_step = window.start_step;
        event_.confirmed = since;
        event_.start_size = window.start_size;
        event_.start_lambda = window.start_lambda;
        event_.window = window.id;
        open_.clear();
    }
}

OrderEvent OrderEventTracker::result() const noexcept {
    OrderEvent event = event_;
    if (!event.found && event.frames > 0 && thresholds_.size > 0) {
        event.time = event.last_frame - thresholds_.persist;
    }
    return event;
}

std::vector<OrderEventTracker::WindowRecord> OrderEventTracker::windows() const {
    std::vector<WindowRecord> records = ended_;
    for (const Window& window : open_) {
        records.push_back(
            {window.start_step, window.start, window.last, window.start_size, window.start_lambda, true, window.id});
    }
    return records;
}

}  // namespace mnemo::analysis

#include "analysis/order_thresholds.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace mnemo::analysis {
namespace {

// The smallest of the sorted values at or above `percent` % of them: the value of rank ceil(percent n / 100).
template <class Value>
Value at_rank(const std::vector<Value>& sorted, std::size_t percent) {
    const std::size_t rank = std::max<std::size_t>(1, (percent * sorted.size() + 99) / 100);
    return sorted[rank - 1];
}

}  // namespace

std::size_t size_threshold(std::span<const ControlRun> runs) {
    std::vector<std::size_t> largest;
    for (const ControlRun& run : runs) {
        largest.insert(largest.end(), run.largest.begin(), run.largest.end());
    }
    if (largest.empty()) {
        return 2;
    }
    std::sort(largest.begin(), largest.end());
    return std::max<std::size_t>(2, at_rank(largest, 99) + 1);
}

double persist_threshold(std::span<const ControlRun> runs) {
    std::vector<double> durations;
    for (const ControlRun& run : runs) {
        for (const OrderEventTracker::WindowRecord& window : run.windows) {
            durations.push_back(window.last - window.start);
        }
    }
    if (durations.empty()) {
        return 0.0;
    }
    std::sort(durations.begin(), durations.end());
    return at_rank(durations, 99);
}

FalseAlarms false_alarms(std::span<const ControlRun> runs, double persist, double horizon) noexcept {
    const auto usable = [persist](const ControlRun& run) { return !run.largest.empty() && lasted(run.last_frame, persist); };
    FalseAlarms alarms;
    alarms.t_obs = std::numeric_limits<double>::infinity();
    for (const ControlRun& run : runs) {
        if (usable(run)) {
            ++alarms.runs;
            alarms.t_obs = std::min(alarms.t_obs, std::max(0.0, run.last_frame - persist));
        }
    }
    if (horizon > 0.0) {
        alarms.t_obs = horizon;
    }
    for (const ControlRun& run : runs) {
        if (usable(run) &&
            std::any_of(run.windows.begin(), run.windows.end(), [&](const OrderEventTracker::WindowRecord& window) {
                return window.start <= alarms.t_obs && lasted(window.last - window.start, persist);
            })) {
            ++alarms.events;
        }
    }
    return alarms;
}

double persist_for_rate(std::span<const ControlRun> runs, double from, double gap, double rate, double horizon) {
    std::vector<double> candidates{from};
    for (const ControlRun& run : runs) {
        for (const OrderEventTracker::WindowRecord& window : run.windows) {
            const double duration = window.last - window.start;
            // Above lasted()'s allowance for rounding, without a frame interval to step by.
            const double next = duration + (gap > 0.0 ? gap : 2e-9 * std::max(1.0, duration));
            if (next > from) {
                candidates.push_back(next);
            }
        }
    }
    std::sort(candidates.begin(), candidates.end());
    for (const double persist : candidates) {
        const FalseAlarms alarms = false_alarms(runs, persist, horizon);
        if (alarms.runs > 0 && static_cast<double>(alarms.events) <= rate * static_cast<double>(alarms.runs)) {
            return persist;
        }
    }
    return std::numeric_limits<double>::quiet_NaN();
}

}  // namespace mnemo::analysis

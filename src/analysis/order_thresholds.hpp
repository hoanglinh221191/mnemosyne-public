#pragma once

#include <cstddef>
#include <span>
#include <vector>

#include "analysis/order_events.hpp"

namespace mnemo::analysis {

// The rule that fixes the thresholds of order events on the runs of a control, before any heldout run is read
// (docs/analysis.md, "Order events"):
//   n_c = 1 + the smallest size at or above 99 % of the largest aligned clusters of the frames after the quench;
//   Q_c = 0;
//   Delta t_persist = the smallest duration at or above 99 % of the windows at n_c, followed without a limit;
// then the false-alarm rate: the fraction of the same runs with an event by T_obs.

// One control run as the rule sees it.
struct ControlRun {
    std::vector<std::size_t> largest;                      // per frame after the quench
    std::vector<OrderEventTracker::WindowRecord> windows;  // at n_c, with an infinite Delta t_persist
    double last_frame = 0.0;                               // from the quench
};

// n_c, at least 2. 2 without frames.
[[nodiscard]] std::size_t size_threshold(std::span<const ControlRun> runs);

// Delta t_persist; windows still open at the last frame count with the duration seen. 0 without a window.
[[nodiscard]] double persist_threshold(std::span<const ControlRun> runs);

struct FalseAlarms {
    double t_obs = 0.0;
    std::size_t runs = 0;    // runs with frames that last Delta t_persist after the quench
    std::size_t events = 0;  // of them, those with an event by T_obs
};

// The events -order-survival would find with these thresholds: a window that lasted `persist` and started by T_obs.
// T_obs is `horizon` when positive, otherwise the shortest follow-up t_end - Delta t_persist of the runs.
[[nodiscard]] FalseAlarms false_alarms(std::span<const ControlRun> runs, double persist, double horizon) noexcept;

// The least Delta t_persist, from `from` up, at which at most `rate` of the runs have an event by T_obs. The
// candidates are `from` and every window's duration plus `gap`, the frame interval: the least value that leaves
// that duration out. NaN when none has runs long enough.
[[nodiscard]] double persist_for_rate(std::span<const ControlRun> runs, double from, double gap, double rate,
                                      double horizon);

}  // namespace mnemo::analysis

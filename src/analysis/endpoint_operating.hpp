#pragma once

#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <vector>

#include "analysis/endpoint_family.hpp"

namespace mnemo::analysis {

// Rule v3 of the endpoint family (proposal v3 of 12 Nov 2026, as approved; docs/analysis.md, "Rule v3"). It changes
// criterion 4 alone and judges it at an operating dg0, on a set of operating runs (the grid 2 of the proposal);
// criteria 1-3 stay those of family_table, pooled over every development run.
//   - A followed event has at least rule.follow_up of frames after its confirmation (T_order + Dt).
//   - A sustained fall is a stretch of K frames in a row after the confirmation whose largest O-O component, oriented
//     or not, is below L/2, with K the frames of the sbar window (500 tau0 at 10 tau0: 50). The stretch lies within
//     the run; it may end with it.
//   - dg0 d is operating for E when (a) E has followed events on at least half of the runs at d, and (b) at most
//     rule.fall_rate of those followed events have a sustained fall.
//   - d*(E) is the highest d such that it and every lower dg0 of the operating runs are operating. E has no d* when
//     the lowest is not.
//   - The endpoint chosen is the smallest L, then the smallest Dt, among those that meet criteria 1-3 and have a d*:
//     the endpoint first, its d* after. It holds at dg0 <= d* only.

// The frames of a window of `window` tau0: the window over the frame interval, rounded, at least 1; 0 with fewer
// than two frames. The frames must be evenly spaced, as for s_bar (std::invalid_argument otherwise).
[[nodiscard]] std::size_t window_frames(std::span<const double> times, double window);

// What follows the confirmation of an event, in the frames strictly after it.
struct FallProfile {
    static constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

    std::size_t stretch = 0;    // K, the frames of a sustained fall
    std::size_t frames = 0;     // frames after the confirmation
    std::size_t below = 0;      // of them, frames whose largest component is below L / 2
    std::size_t longest = 0;    // the longest stretch of such frames in a row
    double sustained = kNan;    // the first frame of the first stretch of K or more; NaN: no sustained fall
    bool median_below = false;  // side report: a window of K frames in a row whose median is below L / 2
    std::size_t final_size = 0; // the largest component of the run's last frame

    [[nodiscard]] bool falls() const noexcept { return longest >= stretch && stretch > 0; }
};

// `confirmed` is the confirmation of an event of `run` at size L = `size`; `stretch` is K, at least 1.
[[nodiscard]] FallProfile fall_profile(const FamilyRun& run, double confirmed, std::size_t size, std::size_t stretch);

// Side reports of the stretch below L/2: the falls with these K instead (frames).
inline constexpr std::size_t kShortStretch = 20;
inline constexpr std::size_t kLongStretch = 100;

// One endpoint at one dg0 of the operating runs.
struct OperatingCell {
    double dg0 = 0.0;
    std::size_t runs = 0;       // usable runs at this dg0
    std::size_t events = 0;     // of them, with an event
    std::size_t followed = 0;   // with a followed event
    std::size_t sustained = 0;  // of the followed events, those with a sustained fall
    std::size_t single = 0;     // those with any frame below L / 2 after the confirmation (the fall of rule v2)
    std::size_t short_falls = 0;   // those with a stretch of kShortStretch frames or more
    std::size_t long_falls = 0;    // those with a stretch of kLongStretch frames or more
    std::size_t median_falls = 0;  // those with a window of K frames whose median is below L / 2
    bool enough = false;        // (a)
    bool committed = false;     // (b)

    [[nodiscard]] bool operating() const noexcept { return enough && committed; }
};

// One endpoint over the operating runs.
struct OperatingRow {
    static constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

    std::size_t size = 0;
    double persist = 0.0;
    std::vector<OperatingCell> cells;  // by dg0, ascending
    double d_star = kNan;   // NaN: no d*
    double highest = kNan;  // the highest operating dg0 on its own; NaN: none

    [[nodiscard]] bool has_d_star() const noexcept { return !std::isnan(d_star); }
};

// outcomes[r][e] and profiles[r][e] as for family_table, over the operating runs alone; dg0[r] is the dg0 of run r.
// A profile counts only where its outcome has an event.
[[nodiscard]] std::vector<OperatingRow> operating_table(std::span<const std::vector<EndpointOutcome>> outcomes,
                                                        std::span<const std::vector<FallProfile>> profiles,
                                                        std::span<const double> dg0,
                                                        std::span<const std::size_t> sizes,
                                                        std::span<const double> persists, const FamilyRule& rule);

// The endpoint rule v3 chooses: of those that meet criteria 1-3 in `rows` (family_table over every development run)
// and have a d* in `operating` (the same endpoints in the same order), the smallest L, then the smallest Dt. npos when
// none does.
[[nodiscard]] std::size_t chosen_operating(std::span<const EndpointRow> rows,
                                           std::span<const OperatingRow> operating) noexcept;

}  // namespace mnemo::analysis

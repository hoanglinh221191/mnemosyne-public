#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <string_view>
#include <vector>

#include "analysis/order_events.hpp"

namespace mnemo::analysis {

// The family of order endpoints E(L, Dt) and the rule that chooses one (docs/analysis.md, "O-O components and the
// endpoint family"), as the MANIFEST of the dg0 grid fixed them on 7 Nov 2026, before its runs:
//   E(L, Dt): the first window of an O-O component of at least L motifs that passes the orientation test, lasting
//   at least Dt; T_order is its start from the quench, and a run without one is censored at t_end - Dt.
// The windows are those of OrderEventTracker. For each L they are followed once without a limit, and the event of
// every Dt is read off them (event_of_windows), as a tracker with that Dt would find it.

inline constexpr std::array<std::size_t, 5> kFamilySizes{16, 24, 32, 48, 64};
inline constexpr std::array<double, 5> kFamilyTimes{0.0, 200.0, 500.0, 1000.0, 2000.0};
// The birth of a winning component: the start of its window at this size, the orientation test left out.
inline constexpr std::size_t kBirthSize = 3;

// The numbers of the selection rule.
struct FamilyRule {
    double s_window = 500.0;      // tau0: sbar, the running mean of s, is taken over this span of frames
    double not_growing = 0.02;    // Neg2: sbar never above s_iso + this
    double growing = 0.05;        // Pos: sbar above s_iso + this at some time,
    double still_growing = 0.02;  //      and above s_iso + this over the last s_window
    double specificity = 0.05;    // events on at most this fraction of Neg2
    double sensitivity = 0.90;    // events on at least this fraction of Pos
    double follow_up = 5000.0;    // tau0 after T_order + Dt that an event must be followed for commitment
    double fall_rate = 0.05;      // at most this fraction of those may fall below L / 2 later
};

// sbar of one run.
struct SBar {
    static constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

    std::size_t frames = 0;  // frames in a window: s_window over the frame interval, rounded; 0 without two frames
    double max = kNan;       // the largest mean over `frames` consecutive frames; NaN with fewer frames than that
    double last = kNan;      // the mean over the last `frames` frames
};

// Throws std::invalid_argument when the frames are not evenly spaced or `s` does not have one value per frame.
[[nodiscard]] SBar s_bar(std::span<const double> times, std::span<const double> s, double window);

// The references of the selection rule, defined without the endpoint.
enum class RunGroup : std::uint8_t {
    kNegative1,    // a matched-control run
    kNegative2,    // a model run that does not grow: sbar never above s_iso + not_growing
    kPositive,     // a model run that grows: sbar above s_iso + growing, and still above s_iso + still_growing at the end
    kUnclassified  // every other model run, and one too short for a window
};
inline constexpr std::size_t kRunGroups = 4;

[[nodiscard]] RunGroup classify(bool control, const SBar& sbar, double s_iso, const FamilyRule& rule) noexcept;
// neg1, neg2, pos, unclassified.
[[nodiscard]] std::string_view group_name(RunGroup group) noexcept;

// s_iso, the O fraction of isolated motifs: 1 / (1 + e^(dg0 + cost)), cost the bending free energy an isolated
// motif pays to be O (3.6 kT for the v03 motif, kappa_d 1 to kappa_o 3; the dg0 scan of 4 Nov 2026).
[[nodiscard]] double isolated_fraction(double dg0, double cost) noexcept;

// One run as the family sees it.
struct FamilyRun {
    bool control = false;
    double s_iso = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> times;         // the frames at or after the quench, from it
    std::vector<std::size_t> largest;  // per frame: the size of the largest O-O component, oriented or not
    std::vector<double> s;             // per frame
    // Per size of the family, in its order: the windows of oriented components of at least that size, followed
    // without a limit; and by window id, the birth of the component that opened it.
    std::vector<std::vector<OrderEventTracker::WindowRecord>> windows;
    std::vector<std::vector<double>> births;
};

// The event that an OrderEventTracker with Delta t_persist = `persist` finds, from the windows of one followed
// without a limit and the frame times from the quench: of the windows that lasted `persist`, the one opened first.
[[nodiscard]] OrderEvent event_of_windows(std::span<const OrderEventTracker::WindowRecord> windows,
                                          std::span<const double> times, double persist);

// A run tells something about E(L, Dt) when it has frames after the quench and, without an event, lasts at
// least Dt after it.
[[nodiscard]] bool usable(const OrderEvent& event) noexcept;

// One run under one endpoint.
struct EndpointOutcome {
    static constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

    OrderEvent event;        // the event, or the censoring time
    double birth = kNan;     // found: the birth of the component that opened its window
    double follow_up = kNan; // found: t_end - confirmed
    bool followed = false;   // found, and followed for at least rule.follow_up
    double fall = kNan;      // found: the first frame after the confirmation whose largest component is below L / 2
    // E(L, 2 Dt): found, and its window.
    bool double_found = false;
    std::size_t double_window = OrderEvent::kNoWindow;
};

// `index` is the position of `size` in the family whose windows `run` holds.
[[nodiscard]] EndpointOutcome endpoint_outcome(const FamilyRun& run, std::size_t index, std::size_t size,
                                               double persist, const FamilyRule& rule);

struct GroupCount {
    std::size_t runs = 0;    // usable runs
    std::size_t events = 0;  // of them, those with an event
};

// One endpoint over the development runs, and the four criteria.
struct EndpointRow {
    std::size_t size = 0;
    double persist = 0.0;
    std::array<GroupCount, kRunGroups> groups{};  // by RunGroup
    std::size_t followed = 0;     // events on model runs followed for rule.follow_up
    std::size_t fell = 0;         // of them, those after which the largest component fell below L / 2
    std::size_t model_events = 0; // events on model runs
    std::size_t same_window = 0;  // of them, those whose window E(L, 2 Dt) picks too
    bool background = false;      // 1: no event on Neg1
    bool specificity = false;     // 2: events on at most rule.specificity of Neg2
    bool sensitivity = false;     // 3: events on at least rule.sensitivity of Pos
    bool commitment = false;      // 4: at most rule.fall_rate of the followed events fell
    // A criterion with no run to test it on is not met.
    [[nodiscard]] bool meets() const noexcept { return background && specificity && sensitivity && commitment; }
};

// outcomes[r][e]: run r under endpoint e = i * persists.size() + j, for sizes[i] and persists[j]. The rows come in
// that order.
[[nodiscard]] std::vector<EndpointRow> family_table(std::span<const std::vector<EndpointOutcome>> outcomes,
                                                    std::span<const RunGroup> groups,
                                                    std::span<const std::size_t> sizes,
                                                    std::span<const double> persists, const FamilyRule& rule);

// The endpoint chosen: of those that meet all four criteria, the smallest L, then the smallest Dt. npos when none.
[[nodiscard]] std::size_t chosen_endpoint(std::span<const EndpointRow> rows) noexcept;

}  // namespace mnemo::analysis

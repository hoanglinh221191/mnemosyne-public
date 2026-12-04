#include "analysis/endpoint_family.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace mnemo::analysis {
namespace {

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

// count / runs at most, or at least, `rate`, but for the last bits of rate * runs.
bool at_most(std::size_t count, std::size_t runs, double rate) noexcept {
    return static_cast<double>(count) <= rate * static_cast<double>(runs) * (1.0 + 1e-12);
}

bool at_least(std::size_t count, std::size_t runs, double rate) noexcept {
    return static_cast<double>(count) >= rate * static_cast<double>(runs) * (1.0 - 1e-12);
}

// a > b but for the last bits: frame times are run_start_time + steps dt.
bool after(double a, double b) noexcept { return a > b + 1e-9 * std::max(1.0, std::abs(b)); }

}  // namespace

SBar s_bar(std::span<const double> times, std::span<const double> s, double window) {
    if (times.size() != s.size()) {
        throw std::invalid_argument("s-bar needs one value of s per frame");
    }
    SBar bar;
    if (times.size() < 2) {
        return bar;
    }
    const double gap = times[1] - times[0];
    for (std::size_t k = 1; k < times.size(); ++k) {
        if (!(gap > 0.0) || std::abs(times[k] - times[k - 1] - gap) > 1e-6 * gap) {
            throw std::invalid_argument("s-bar needs evenly spaced frames");
        }
    }
    bar.frames = std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(window / gap)));
    if (s.size() < bar.frames) {
        return bar;
    }
    for (std::size_t end = bar.frames; end <= s.size(); ++end) {
        double sum = 0.0;
        for (std::size_t k = end - bar.frames; k < end; ++k) {
            sum += s[k];
        }
        const double mean = sum / static_cast<double>(bar.frames);
        bar.max = std::isnan(bar.max) ? mean : std::max(bar.max, mean);
        bar.last = mean;
    }
    return bar;
}

RunGroup classify(bool control, const SBar& sbar, double s_iso, const FamilyRule& rule) noexcept {
    if (control) {
        return RunGroup::kNegative1;
    }
    if (std::isnan(sbar.max)) {
        return RunGroup::kUnclassified;
    }
    if (sbar.max <= s_iso + rule.not_growing) {
        return RunGroup::kNegative2;
    }
    if (sbar.max > s_iso + rule.growing && sbar.last > s_iso + rule.still_growing) {
        return RunGroup::kPositive;
    }
    return RunGroup::kUnclassified;
}

std::string_view group_name(RunGroup group) noexcept {
    switch (group) {
    case RunGroup::kNegative1:
        return "neg1";
    case RunGroup::kNegative2:
        return "neg2";
    case RunGroup::kPositive:
        return "pos";
    case RunGroup::kUnclassified:
        break;
    }
    return "unclassified";
}

double isolated_fraction(double dg0, double cost) noexcept { return 1.0 / (1.0 + std::exp(dg0 + cost)); }

OrderEvent event_of_windows(std::span<const OrderEventTracker::WindowRecord> windows, std::span<const double> times,
                            double persist) {
    OrderEvent event;
    event.frames = times.size();
    if (times.empty()) {
        return event;
    }
    event.first_frame = times.front();
    event.last_frame = times.back();
    // A tracker with this `persist` stops at the first frame at which an open window has lasted it, and takes the
    // oldest open window there. Let W be the first-opened window that lasted `persist`. A window opened before W
    // ended before lasting it, and one opened after W started no earlier, so no window lasts `persist` before W
    // does; at that frame W is open and the oldest window that has. Until then the windows are those followed
    // without a limit.
    const OrderEventTracker::WindowRecord* first = nullptr;
    for (const OrderEventTracker::WindowRecord& window : windows) {
        if (lasted(window.last - window.start, persist) && (first == nullptr || window.id < first->id)) {
            first = &window;
        }
    }
    if (first == nullptr) {
        event.time = event.last_frame - persist;
        return event;
    }
    event.found = true;
    event.time = first->start;
    event.start_step = first->start_step;
    event.start_size = first->start_size;
    event.start_lambda = first->start_lambda;
    event.window = first->id;
    for (const double t : times) {
        if (!after(first->start, t) && lasted(t - first->start, persist)) {
            event.confirmed = t;
            break;
        }
    }
    return event;
}

bool usable(const OrderEvent& event) noexcept { return event.frames > 0 && (event.found || event.time >= 0.0); }

EndpointOutcome endpoint_outcome(const FamilyRun& run, std::size_t index, std::size_t size, double persist,
                                 const FamilyRule& rule) {
    if (index >= run.windows.size() || index >= run.births.size()) {
        throw std::invalid_argument("a run of the endpoint family has no windows for this size");
    }
    EndpointOutcome outcome;
    outcome.event = event_of_windows(run.windows[index], run.times, persist);
    const OrderEvent twice = event_of_windows(run.windows[index], run.times, 2.0 * persist);
    outcome.double_found = twice.found;
    outcome.double_window = twice.window;
    if (!outcome.event.found) {
        return outcome;
    }
    const OrderEvent& event = outcome.event;
    const std::vector<double>& births = run.births[index];
    outcome.birth = event.window < births.size() ? births[event.window] : kNan;
    outcome.follow_up = event.last_frame - event.confirmed;
    outcome.followed = lasted(outcome.follow_up, rule.follow_up);
    for (std::size_t k = 0; k < run.times.size() && k < run.largest.size(); ++k) {
        if (after(run.times[k], event.confirmed) && 2 * run.largest[k] < size) {
            outcome.fall = run.times[k];
            break;
        }
    }
    return outcome;
}

std::vector<EndpointRow> family_table(std::span<const std::vector<EndpointOutcome>> outcomes,
                                      std::span<const RunGroup> groups, std::span<const std::size_t> sizes,
                                      std::span<const double> persists, const FamilyRule& rule) {
    if (outcomes.size() != groups.size()) {
        throw std::invalid_argument("the endpoint family needs a group for every run");
    }
    std::vector<EndpointRow> rows;
    for (std::size_t i = 0; i < sizes.size(); ++i) {
        for (std::size_t j = 0; j < persists.size(); ++j) {
            const std::size_t e = i * persists.size() + j;
            EndpointRow row;
            row.size = sizes[i];
            row.persist = persists[j];
            for (std::size_t r = 0; r < outcomes.size(); ++r) {
                if (e >= outcomes[r].size()) {
                    throw std::invalid_argument("a run of the endpoint family lacks an endpoint");
                }
                const EndpointOutcome& outcome = outcomes[r][e];
                if (!usable(outcome.event)) {
                    continue;
                }
                GroupCount& count = row.groups[static_cast<std::size_t>(groups[r])];
                ++count.runs;
                count.events += outcome.event.found ? 1 : 0;
                if (groups[r] == RunGroup::kNegative1 || !outcome.event.found) {
                    continue;
                }
                ++row.model_events;
                row.same_window += outcome.double_found && outcome.double_window == outcome.event.window ? 1 : 0;
                if (outcome.followed) {
                    ++row.followed;
                    row.fell += std::isnan(outcome.fall) ? 0 : 1;
                }
            }
            const GroupCount& neg1 = row.groups[static_cast<std::size_t>(RunGroup::kNegative1)];
            const GroupCount& neg2 = row.groups[static_cast<std::size_t>(RunGroup::kNegative2)];
            const GroupCount& pos = row.groups[static_cast<std::size_t>(RunGroup::kPositive)];
            row.background = neg1.runs > 0 && neg1.events == 0;
            row.specificity = neg2.runs > 0 && at_most(neg2.events, neg2.runs, rule.specificity);
            row.sensitivity = pos.runs > 0 && at_least(pos.events, pos.runs, rule.sensitivity);
            row.commitment = row.followed > 0 && at_most(row.fell, row.followed, rule.fall_rate);
            rows.push_back(row);
        }
    }
    return rows;
}

std::size_t chosen_endpoint(std::span<const EndpointRow> rows) noexcept {
    std::size_t chosen = static_cast<std::size_t>(-1);
    for (std::size_t e = 0; e < rows.size(); ++e) {
        if (!rows[e].meets()) {
            continue;
        }
        if (chosen == static_cast<std::size_t>(-1) || rows[e].size < rows[chosen].size ||
            (rows[e].size == rows[chosen].size && rows[e].persist < rows[chosen].persist)) {
            chosen = e;
        }
    }
    return chosen;
}

}  // namespace mnemo::analysis

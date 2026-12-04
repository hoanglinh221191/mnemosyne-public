#include "analysis/endpoint_operating.hpp"

#include <algorithm>
#include <map>
#include <stdexcept>

namespace mnemo::analysis {
namespace {

// a > b but for the last bits: frame times are run_start_time + steps dt.
bool after(double a, double b) noexcept { return a > b + 1e-9 * std::max(1.0, std::abs(b)); }

// count / runs at most `rate`, but for the last bits of rate * runs.
bool at_most(std::size_t count, std::size_t runs, double rate) noexcept {
    return static_cast<double>(count) <= rate * static_cast<double>(runs) * (1.0 + 1e-12);
}

// Whether the median of a window of `k` values, `below` of them under L/2 (2 n < size), is under L/2. The values under
// L/2 are the smallest of the window, so for even k with exactly k/2 of them the median is the mean of the largest of
// those and the smallest of the rest, which `largest_below` and `smallest_rest` give.
bool median_under(std::size_t k, std::size_t below, std::size_t size, std::size_t largest_below,
                  std::size_t smallest_rest) noexcept {
    if (k % 2 == 1) {
        return 2 * below > k;
    }
    if (2 * below > k) {
        return true;
    }
    return 2 * below == k && largest_below + smallest_rest < size;
}

}  // namespace

std::size_t window_frames(std::span<const double> times, double window) {
    if (times.size() < 2) {
        return 0;
    }
    const double gap = times[1] - times[0];
    for (std::size_t k = 1; k < times.size(); ++k) {
        if (!(gap > 0.0) || std::abs(times[k] - times[k - 1] - gap) > 1e-6 * gap) {
            throw std::invalid_argument("the window of a sustained fall needs evenly spaced frames");
        }
    }
    return std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(window / gap)));
}

FallProfile fall_profile(const FamilyRun& run, double confirmed, std::size_t size, std::size_t stretch) {
    if (stretch == 0) {
        throw std::invalid_argument("a sustained fall needs a stretch of at least one frame");
    }
    FallProfile profile;
    profile.stretch = stretch;
    if (run.largest.empty() || std::isnan(confirmed)) {
        return profile;
    }
    profile.final_size = run.largest.back();
    const std::size_t frames = std::min(run.times.size(), run.largest.size());
    std::size_t first = 0;  // the first frame after the confirmation
    while (first < frames && !after(run.times[first], confirmed)) {
        ++first;
    }
    const auto under = [&](std::size_t k) { return 2 * run.largest[k] < size; };
    std::size_t current = 0;
    for (std::size_t k = first; k < frames; ++k) {
        ++profile.frames;
        if (!under(k)) {
            current = 0;
            continue;
        }
        ++profile.below;
        ++current;
        profile.longest = std::max(profile.longest, current);
        if (current == stretch && std::isnan(profile.sustained)) {
            profile.sustained = run.times[k + 1 - stretch];
        }
    }
    // Windows of K frames in a row: a sliding count of the frames under L/2, and the two middle values only when an
    // even window splits evenly.
    std::size_t below = 0;
    for (std::size_t k = first; k < frames && !profile.median_below; ++k) {
        below += under(k) ? 1 : 0;
        if (k >= first + stretch) {
            below -= under(k - stretch) ? 1 : 0;
        }
        if (k + 1 < first + stretch) {
            continue;
        }
        std::size_t largest_below = 0;
        std::size_t smallest_rest = 0;
        if (stretch % 2 == 0 && 2 * below == stretch) {
            smallest_rest = static_cast<std::size_t>(-1);
            for (std::size_t j = k + 1 - stretch; j <= k; ++j) {
                if (under(j)) {
                    largest_below = std::max(largest_below, run.largest[j]);
                } else {
                    smallest_rest = std::min(smallest_rest, run.largest[j]);
                }
            }
        }
        profile.median_below = median_under(stretch, below, size, largest_below, smallest_rest);
    }
    return profile;
}

std::vector<OperatingRow> operating_table(std::span<const std::vector<EndpointOutcome>> outcomes,
                                          std::span<const std::vector<FallProfile>> profiles,
                                          std::span<const double> dg0, std::span<const std::size_t> sizes,
                                          std::span<const double> persists, const FamilyRule& rule) {
    if (outcomes.size() != profiles.size() || outcomes.size() != dg0.size()) {
        throw std::invalid_argument("the operating table needs an outcome, a profile and a dg0 for every run");
    }
    std::vector<double> values(dg0.begin(), dg0.end());
    std::sort(values.begin(), values.end());
    values.erase(std::unique(values.begin(), values.end()), values.end());
    std::vector<OperatingRow> rows;
    for (std::size_t i = 0; i < sizes.size(); ++i) {
        for (std::size_t j = 0; j < persists.size(); ++j) {
            const std::size_t e = i * persists.size() + j;
            OperatingRow row;
            row.size = sizes[i];
            row.persist = persists[j];
            std::map<double, OperatingCell> cells;
            for (const double value : values) {
                cells[value].dg0 = value;
            }
            for (std::size_t r = 0; r < outcomes.size(); ++r) {
                if (e >= outcomes[r].size() || e >= profiles[r].size()) {
                    throw std::invalid_argument("an operating run lacks an endpoint");
                }
                const EndpointOutcome& outcome = outcomes[r][e];
                if (!usable(outcome.event)) {
                    continue;
                }
                OperatingCell& cell = cells[dg0[r]];
                ++cell.runs;
                if (!outcome.event.found) {
                    continue;
                }
                ++cell.events;
                if (!outcome.followed) {
                    continue;
                }
                const FallProfile& profile = profiles[r][e];
                ++cell.followed;
                cell.sustained += profile.falls() ? 1 : 0;
                cell.single += profile.below > 0 ? 1 : 0;
                cell.short_falls += profile.longest >= kShortStretch ? 1 : 0;
                cell.long_falls += profile.longest >= kLongStretch ? 1 : 0;
                cell.median_falls += profile.median_below ? 1 : 0;
            }
            bool contiguous = true;
            for (auto& [value, cell] : cells) {
                cell.enough = cell.runs > 0 && 2 * cell.followed >= cell.runs;
                cell.committed = cell.followed > 0 && at_most(cell.sustained, cell.followed, rule.fall_rate);
                if (cell.operating()) {
                    row.highest = value;
                    if (contiguous) {
                        row.d_star = value;
                    }
                } else {
                    contiguous = false;
                }
                row.cells.push_back(cell);
            }
            rows.push_back(row);
        }
    }
    return rows;
}

std::size_t chosen_operating(std::span<const EndpointRow> rows, std::span<const OperatingRow> operating) noexcept {
    std::size_t chosen = static_cast<std::size_t>(-1);
    for (std::size_t e = 0; e < rows.size() && e < operating.size(); ++e) {
        const EndpointRow& row = rows[e];
        if (!(row.background && row.specificity && row.sensitivity) || !operating[e].has_d_star()) {
            continue;
        }
        if (chosen == static_cast<std::size_t>(-1) || row.size < rows[chosen].size ||
            (row.size == rows[chosen].size && row.persist < rows[chosen].persist)) {
            chosen = e;
        }
    }
    return chosen;
}

}  // namespace mnemo::analysis

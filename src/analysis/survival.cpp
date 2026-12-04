#include "analysis/survival.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "rng/pcg32.hpp"

namespace mnemo::analysis {
namespace {

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

// The value at fraction q of sorted values, by linear interpolation between order statistics.
double quantile_of_sorted(const std::vector<double>& sorted, double q) {
    const double position = q * static_cast<double>(sorted.size() - 1);
    const auto below = static_cast<std::size_t>(std::floor(position));
    const std::size_t above = std::min(below + 1, sorted.size() - 1);
    const double fraction = position - static_cast<double>(below);
    return sorted[below] + fraction * (sorted[above] - sorted[below]);
}

}  // namespace

std::vector<SurvivalStep> kaplan_meier(std::span<const SurvivalTime> times) {
    std::vector<SurvivalTime> sorted(times.begin(), times.end());
    for (const SurvivalTime& time : sorted) {
        if (!std::isfinite(time.time)) {
            throw std::invalid_argument("a survival time is not finite");
        }
    }
    std::sort(sorted.begin(), sorted.end(),
              [](const SurvivalTime& a, const SurvivalTime& b) { return a.time < b.time; });
    std::vector<SurvivalStep> steps;
    double survival = 1.0;
    std::size_t k = 0;
    while (k < sorted.size()) {
        SurvivalStep step;
        step.time = sorted[k].time;
        step.at_risk = sorted.size() - k;
        for (; k < sorted.size() && sorted[k].time == step.time; ++k) {
            ++(sorted[k].event ? step.events : step.censored);
        }
        survival *= 1.0 - static_cast<double>(step.events) / static_cast<double>(step.at_risk);
        step.survival = survival;
        steps.push_back(step);
    }
    return steps;
}

double survival_at(std::span<const SurvivalStep> steps, double t) noexcept {
    double survival = 1.0;
    for (const SurvivalStep& step : steps) {
        if (step.time > t) {
            break;
        }
        survival = step.survival;
    }
    return survival;
}

double restricted_mean(std::span<const SurvivalStep> steps, double horizon) noexcept {
    double area = 0.0;
    double survival = 1.0;
    double previous = 0.0;
    for (const SurvivalStep& step : steps) {
        if (step.time > horizon) {
            break;
        }
        if (step.time > previous) {
            area += survival * (step.time - previous);
            previous = step.time;
        }
        survival = step.survival;
    }
    return area + survival * std::max(0.0, horizon - previous);
}

SurvivalIntervals bootstrap_survival(std::span<const SurvivalTime> times, double horizon, std::size_t resamples,
                                     double level, std::uint64_t seed) {
    SurvivalIntervals intervals{kNan, kNan, kNan, kNan};
    if (times.empty() || resamples < 2) {
        return intervals;
    }
    rng::Pcg32 random(seed, 0);
    std::vector<double> probability;
    std::vector<double> mean;
    probability.reserve(resamples);
    mean.reserve(resamples);
    std::vector<SurvivalTime> sample(times.size());
    for (std::size_t r = 0; r < resamples; ++r) {
        for (SurvivalTime& drawn : sample) {
            drawn = times[std::min(times.size() - 1,
                                   static_cast<std::size_t>(random.next_unit() * static_cast<double>(times.size())))];
        }
        const std::vector<SurvivalStep> steps = kaplan_meier(sample);
        probability.push_back(1.0 - survival_at(steps, horizon));
        mean.push_back(restricted_mean(steps, horizon));
    }
    std::sort(probability.begin(), probability.end());
    std::sort(mean.begin(), mean.end());
    intervals.probability_low = quantile_of_sorted(probability, 0.5 * (1.0 - level));
    intervals.probability_high = quantile_of_sorted(probability, 0.5 * (1.0 + level));
    intervals.mean_low = quantile_of_sorted(mean, 0.5 * (1.0 - level));
    intervals.mean_high = quantile_of_sorted(mean, 0.5 * (1.0 + level));
    return intervals;
}

ProportionInterval wilson_interval(std::size_t events, std::size_t trials, double z) noexcept {
    if (trials == 0) {
        return {kNan, kNan};
    }
    const auto n = static_cast<double>(trials);
    const double p = static_cast<double>(events) / n;
    const double z2 = z * z;
    const double scale = 1.0 + z2 / n;
    const double centre = (p + z2 / (2.0 * n)) / scale;
    const double half = z * std::sqrt(p * (1.0 - p) / n + z2 / (4.0 * n * n)) / scale;
    return {std::max(0.0, centre - half), std::min(1.0, centre + half)};
}

}  // namespace mnemo::analysis

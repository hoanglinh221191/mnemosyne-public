#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace mnemo::analysis {

// The time to an event in one replica, or the last time it was seen without one (right-censored).
struct SurvivalTime {
    double time = 0.0;
    bool event = false;
};

// One step of a Kaplan-Meier estimate, at a time with events, censorings or both.
struct SurvivalStep {
    double time = 0.0;
    std::size_t at_risk = 0;   // replicas whose time is this one or later
    std::size_t events = 0;    // at exactly this time
    std::size_t censored = 0;  // at exactly this time; they are still at risk here, the usual convention
    double survival = 1.0;     // S(time), the events at this time included
};

// The Kaplan-Meier product-limit estimate, one step per distinct time.
[[nodiscard]] std::vector<SurvivalStep> kaplan_meier(std::span<const SurvivalTime> times);

// S(t), right-continuous: 1 before the first event.
[[nodiscard]] double survival_at(std::span<const SurvivalStep> steps, double t) noexcept;

// The restricted mean: the area under S from 0 to `horizon`.
[[nodiscard]] double restricted_mean(std::span<const SurvivalStep> steps, double horizon) noexcept;

struct SurvivalIntervals {
    double probability_low = 0.0;  // of P(T <= horizon) = 1 - S(horizon)
    double probability_high = 0.0;
    double mean_low = 0.0;         // of the restricted mean to `horizon`
    double mean_high = 0.0;
};

// Percentile bootstrap over the replicas: `resamples` sets of as many replicas, drawn with replacement with
// rng::Pcg32(seed, 0), and the two-sided intervals at `level`, by linear interpolation between order statistics.
[[nodiscard]] SurvivalIntervals bootstrap_survival(std::span<const SurvivalTime> times, double horizon,
                                                   std::size_t resamples, double level, std::uint64_t seed);

struct ProportionInterval {
    double low = 0.0;
    double high = 0.0;
};

// The Wilson score interval of `events` in `trials`, two-sided at the standard normal quantile z.
[[nodiscard]] ProportionInterval wilson_interval(std::size_t events, std::size_t trials, double z) noexcept;

}  // namespace mnemo::analysis

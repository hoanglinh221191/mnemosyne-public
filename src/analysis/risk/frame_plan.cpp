#include "analysis/risk/frame_plan.hpp"

#include <cmath>
#include <format>
#include <stdexcept>

namespace mnemo::analysis::risk {
namespace {

std::uint64_t whole_steps(double tau, double dt, const char* what) {
    const double steps = tau / dt;
    const double rounded = std::round(steps);
    if (!(tau >= 0.0) || !std::isfinite(steps) || std::abs(steps - rounded) > 1e-9 * std::max(1.0, rounded)) {
        throw std::invalid_argument(std::format("risk windows: {} {} tau0 is not a whole number of steps of {}", what, tau, dt));
    }
    return static_cast<std::uint64_t>(rounded);
}

}  // namespace

FramePlan plan_frames(std::span<const std::uint64_t> frame_steps, double dt, const WindowSpec& spec) {
    if (frame_steps.empty()) {
        throw std::invalid_argument("risk windows: the run has no frame");
    }
    if (spec.ages.empty() || spec.ages.size() > 255) {
        throw std::invalid_argument("risk windows: give between 1 and 255 ages");
    }
    FramePlan plan;
    plan.origin_step = frame_steps.front();
    plan.horizon_steps = whole_steps(spec.horizon, dt, "the horizon");
    if (plan.horizon_steps == 0) {
        throw std::invalid_argument("risk windows: the horizon must be at least one step");
    }
    const std::uint64_t half = whole_steps(spec.half, dt, "the half width");
    std::vector<std::uint64_t> lo(spec.ages.size());
    std::vector<std::uint64_t> hi(spec.ages.size());
    for (std::size_t k = 0; k < spec.ages.size(); ++k) {
        const std::uint64_t age = whole_steps(spec.ages[k], dt, "the age");
        if (age < half) {
            throw std::invalid_argument(std::format("risk windows: age {} is shorter than the half width {}", spec.ages[k], spec.half));
        }
        lo[k] = plan.origin_step + age - half;
        hi[k] = plan.origin_step + age + half;
        for (std::size_t j = 0; j < k; ++j) {
            if (lo[k] <= hi[j] && lo[j] <= hi[k]) {
                throw std::invalid_argument(std::format("risk windows: ages {} and {} overlap", spec.ages[j], spec.ages[k]));
            }
        }
    }
    const std::uint64_t last = frame_steps.back();
    std::vector<std::size_t> counts(spec.ages.size(), 0);
    std::uint64_t previous = 0;
    for (std::size_t i = 0; i < frame_steps.size(); ++i) {
        const std::uint64_t step = frame_steps[i];
        if (i > 0 && step <= previous) {
            if (step == previous) {
                continue;  // a frame written again when a segment started
            }
            throw std::invalid_argument(std::format("risk windows: frame steps go back from {} to {}", previous, step));
        }
        previous = step;
        for (std::size_t k = 0; k < spec.ages.size(); ++k) {
            if (step >= lo[k] && step <= hi[k]) {
                if (step + plan.horizon_steps > last) {
                    throw std::invalid_argument(std::format(
                        "risk windows: frame {} plus the horizon reaches beyond the run's last frame {}", step, last));
                }
                plan.steps.push_back(step);
                plan.window.push_back(static_cast<std::uint8_t>(k));
                plan.frame_index.push_back(i);
                ++counts[k];
            }
        }
    }
    for (std::size_t k = 0; k < spec.ages.size(); ++k) {
        if (counts[k] == 0) {
            throw std::invalid_argument(std::format("risk windows: no frame at age {} +- {} tau0", spec.ages[k], spec.half));
        }
    }
    return plan;
}

}  // namespace mnemo::analysis::risk

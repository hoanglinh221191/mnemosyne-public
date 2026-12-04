#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace mnemo::analysis::risk {

// The windows of the risk set (docs/analysis.md, "Second link"): frames whose age, the time since the run's
// first frame, lies within `half` of one of the ages, and the horizon of an event after each frame. In tau0.
struct WindowSpec {
    std::vector<double> ages{1000.0, 10000.0, 19000.0};
    double half = 500.0;
    double horizon = 2.0;
};

// The frames picked from a run, as steps, with their window.
struct FramePlan {
    std::uint64_t origin_step = 0;    // the run's first frame: age 0
    std::uint64_t horizon_steps = 0;  // an event counts at s < step <= s + horizon_steps
    std::vector<std::uint64_t> steps;
    std::vector<std::uint8_t> window;  // index into WindowSpec::ages
    std::vector<std::size_t> frame_index;  // position among the run's frames
};

// Picks the frames of every window by step, exactly: a frame is in window k when
// origin + round(age_k / dt) - round(half / dt) <= step <= origin + round(age_k / dt) + round(half / dt).
// Throws std::invalid_argument when an age, the half width or the horizon is not a whole number of steps (to 1e-9),
// when windows overlap, when a window holds no frame, or when the last frame of a window plus the horizon lies
// beyond the run's last frame (its events would be cut off). A step seen twice keeps its first frame.
[[nodiscard]] FramePlan plan_frames(std::span<const std::uint64_t> frame_steps, double dt, const WindowSpec& spec);

}  // namespace mnemo::analysis::risk

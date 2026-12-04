#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

#include "analysis/clusters.hpp"

namespace mnemo::analysis {

// Thresholds of an order event (docs/analysis.md, "Order events"), fixed on a control before the runs they are
// applied to. A frame qualifies when it holds an aligned cluster of at least `size` O motifs whose lambda_max is
// at least `lambda`. With O-O components as the objects the caller picks the qualifying ones (add_objects), and
// `lambda` is not used.
struct OrderThresholds {
    std::size_t size = 0;  // n_c; 0: no events
    double lambda = 0.0;   // Q_c
    double persist = 0.0;  // Delta t_persist, tau0
};

// An object of one frame that qualifies for an order event, as the tracker follows it: an aligned cluster or an
// O-O component.
struct TrackedObject {
    const std::vector<std::uint32_t>* members = nullptr;  // ascending, not empty
    double order = 0.0;  // its order measure, kept for the window it opens: lambda_max of Q, or Pbar2
};

// Whether a window of this duration has lasted Delta t_persist. Frame times are run_start_time + steps dt, so a
// duration meant to equal it can miss it in the last bits; those count.
[[nodiscard]] bool lasted(double duration, double persist) noexcept;

// The order event of one run. Times run from the quench.
struct OrderEvent {
    static constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
    static constexpr std::size_t kNoWindow = std::numeric_limits<std::size_t>::max();

    bool found = false;
    // Found: T_order, the start of the first window that lasted `persist`. Otherwise the censoring time
    // t_end - persist, the latest start such a window could have had and still been seen. NaN without frames.
    double time = kNan;
    std::uint64_t start_step = 0;  // found: the frame that opens the window
    double confirmed = kNan;       // found: the frame at which the window had lasted `persist`
    std::size_t start_size = 0;    // found: the object that opens the window
    double start_lambda = kNan;    // its order measure: lambda_max of Q of a cluster, Pbar2 of a component
    std::size_t frames = 0;        // frames at or after the quench
    double first_frame = kNan;     // the first and last of them
    double last_frame = kNan;
    std::size_t window = kNoWindow;  // found: the id of the window (OrderEventTracker::WindowRecord::id)
};

// Follows the qualifying objects from frame to frame. A window opens on a qualifying object and goes on to the
// next frame when a qualifying object there keeps at least half of its members (the one that keeps the most).
// Windows that go on with the same object share their future, so only the earliest of them is kept.
class OrderEventTracker {
public:
    // A window as the survey of a control sees it (persist infinite, so that no event stops the tracking).
    struct WindowRecord {
        std::uint64_t start_step = 0;
        double start = 0.0;  // from the quench
        double last = 0.0;   // the last frame it was seen in, from the quench
        std::size_t start_size = 0;
        double start_lambda = 0.0;  // the order measure of the object that opened it
        bool open = false;   // still going on at the last frame
        std::size_t id = 0;  // windows are numbered from 0 in the order they open, those of one frame in the
                             // order of their objects
    };

    // The window that holds a qualifying object of the last frame added.
    struct Owner {
        std::size_t window = 0;  // its id
        double start = 0.0;      // its start, from the quench
    };

    OrderEventTracker(const OrderThresholds& thresholds, double quench_time) noexcept;

    // Frames in order of time; those before the quench are left out. After the event only the frames are counted.
    // The clusters that qualify are those of at least `size` O motifs with lambda_max at least `lambda`.
    void add(std::uint64_t step, double time, const std::vector<AlignedCluster>& clusters);
    // The same with the qualifying objects chosen by the caller, in the order in which ties between them go: the
    // largest first.
    void add_objects(std::uint64_t step, double time, std::span<const TrackedObject> qualifying);

    [[nodiscard]] bool found() const noexcept { return event_.found; }
    [[nodiscard]] OrderEvent result() const noexcept;
    // The windows that ended, in the order they did, then those still open, oldest first. A window that went on
    // with the same object as an older one is left out: from then on it is the older one.
    [[nodiscard]] std::vector<WindowRecord> windows() const;
    // After a frame at or after the quench, before the event: the window of each qualifying object of that frame,
    // in their order. Every qualifying object has one, an older window or one it opened. Empty otherwise.
    [[nodiscard]] const std::vector<Owner>& owners() const noexcept { return owners_; }
    // The windows opened so far; the next one gets this id.
    [[nodiscard]] std::size_t opened() const noexcept { return next_id_; }

private:
    struct Window {
        std::uint64_t start_step = 0;
        double start = 0.0;
        double last = 0.0;
        std::size_t start_size = 0;
        double start_lambda = 0.0;
        std::size_t id = 0;
        std::vector<std::uint32_t> members;  // of its object in the last frame, ascending
    };

    OrderThresholds thresholds_;
    double quench_ = 0.0;
    std::vector<Window> open_;  // by start
    std::vector<WindowRecord> ended_;
    std::vector<Owner> owners_;
    std::size_t next_id_ = 0;
    OrderEvent event_;
};

}  // namespace mnemo::analysis

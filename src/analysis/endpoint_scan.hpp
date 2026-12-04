#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <vector>

#include "analysis/components.hpp"
#include "analysis/endpoint_family.hpp"
#include "analysis/order_events.hpp"
#include "io/frame_codec.hpp"
#include "model/topology.hpp"

namespace mnemo::analysis {

// The O-O components of one frame as -order-endpoints records them (largest_components.csv).
struct ComponentFrame {
    static constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

    std::uint64_t step = 0;
    double time = 0.0;              // from the quench
    std::size_t o_motifs = 0;
    double s = 0.0;                 // O motifs over all motifs
    std::size_t multiple = 0;       // components of two or more motifs
    std::size_t in_three = 0;       // motifs in components of three or more
    std::size_t largest = 0;        // the size of the largest component; 0 without an O motif
    bool largest_ring = false;
    double largest_pbar2 = kNan;
    double largest_null_max = kNan;
    std::size_t oriented_largest = 0;  // the size of the largest component that passes the orientation test
};

// Reads the frames of one run for the endpoint family: the O-O components of every frame with their null, the
// windows of oriented components of at least L motifs for every L of the family, followed without a limit, and the
// windows of components of kBirthSize or more (no orientation test), which give each window its birth.
class EndpointScan {
public:
    // `sizes` ascending, each at least kBirthSize; the null of each frame deals `shuffles` times, seeded with the
    // frame's step. Throws std::invalid_argument otherwise.
    EndpointScan(std::span<const std::size_t> sizes, std::size_t shuffles, double quench);

    // Frames in order of time; those before the quench are left out (nullopt).
    std::optional<ComponentFrame> add(const model::Topology& topology, const io::Frame& frame);

    // The run as the family sees it; `control` marks a run of the matched control.
    [[nodiscard]] FamilyRun run(bool control, double s_iso) const;

private:
    std::vector<std::size_t> sizes_;
    std::size_t shuffles_ = 0;
    double quench_ = 0.0;
    OrderEventTracker birth_;
    std::vector<OrderEventTracker> trackers_;  // per size
    std::vector<std::vector<double>> births_;  // per size, by window id
    std::vector<double> times_;
    std::vector<std::size_t> largest_;
    std::vector<double> s_;
};

}  // namespace mnemo::analysis

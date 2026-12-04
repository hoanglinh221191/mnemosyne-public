#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "io/frame_codec.hpp"
#include "model/topology.hpp"

namespace mnemo::analysis {

// Mean squared displacements of the beads and of the chains' centres of mass between two frames, with the
// displacement of the whole system's centre of mass taken out: the collective drift, zero up to rounding
// under DPD and a random walk under the Langevin control (plan v02, section 7: "subtract the motion of the
// droplet as a whole"). Positions are unwrapped, so displacements need no minimum image.
struct Displacements {
    double beads = 0.0;
    double chains = 0.0;
};

// Two-time MSD: keeps the frames of the chosen origins and gives, for every later frame added, the MSD from
// each origin before it, MSD(t_w, t) with t_w the origin's time.
class MsdFromOrigins {
public:
    struct Row {
        std::uint64_t origin_step = 0;
        double origin_time = 0.0;
        std::uint64_t step = 0;
        double time = 0.0;
        Displacements msd;
    };

    // origins: indices of frames in the order they will be added.
    MsdFromOrigins(const model::Topology& topology, std::vector<std::size_t> origins);

    // Adds frame `index`; frames must come in order.
    void add(std::size_t index, const io::Frame& frame);

    [[nodiscard]] const std::vector<Row>& rows() const noexcept { return rows_; }

private:
    struct Snapshot {
        std::uint64_t step = 0;
        double time = 0.0;
        std::vector<double> beads;   // x y z per bead, centre of mass removed
        std::vector<double> chains;  // x y z per chain centre of mass, centre of mass removed
    };

    [[nodiscard]] Snapshot snapshot_of(const io::Frame& frame) const;

    const model::Topology* topology_;
    std::vector<std::size_t> origins_;
    std::size_t next_origin_ = 0;
    std::vector<Snapshot> kept_;
    std::vector<Row> rows_;
};

// Rows of equal lag (in steps) averaged over their origins: the stationary MSD, meaningful only where the
// system does not age (the liquid of gate P1).
struct LagRow {
    std::uint64_t lag_steps = 0;
    double lag_time = 0.0;
    std::size_t origins = 0;
    Displacements msd;
};

[[nodiscard]] std::vector<LagRow> average_by_lag(const std::vector<MsdFromOrigins::Row>& rows);

}  // namespace mnemo::analysis

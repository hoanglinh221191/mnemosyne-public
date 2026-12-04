#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

#include "exec/executor.hpp"
#include "io/frame_codec.hpp"
#include "model/topology.hpp"

namespace mnemo::analysis {

// Two-time overlap of pair distances (Takaki and Thirumalai, PNAS 121, e2409973121, 2024, eqs. 3, 6 and 7).
// Over the pairs of beads, within and between chains, that are not bonded neighbours:
//   overlap(t_w, t)  = the fraction whose distance R_ij = |r_i - r_j| changed by less than `threshold`
//                      between t_w and t (sigma in that paper),
//   pair_msd(t_w, t) = the mean of (R_ij(t) - R_ij(t_w))^2.
// Distances are minimum-image distances, which change continuously as beads move and do not see the drift of
// the system. The dense columns do the same over the pairs whose two beads both lie in the dense window at
// t_w, the core of a slab; an origin without a slab has none of them (dense_pairs = 0, NaN).
// Each comparison is a pass over all N (N - 1) / 2 pairs, so it is made at the given lags only, not at every
// later frame. The pass runs on the executor in fixed blocks, so the rows do not depend on the thread count.
class OverlapFromAges {
public:
    struct Row {
        std::uint64_t origin_step = 0;
        double origin_time = 0.0;
        std::uint64_t step = 0;
        double time = 0.0;
        std::uint64_t pairs = 0;
        double overlap = 0.0;
        double pair_msd = 0.0;
        std::uint64_t dense_pairs = 0;
        double dense_overlap = std::numeric_limits<double>::quiet_NaN();
        double dense_pair_msd = std::numeric_limits<double>::quiet_NaN();
    };

    // ages: indices of the origin frames; lags: numbers of frames after an origin at which to compare.
    OverlapFromAges(const model::Topology& topology, std::vector<std::size_t> ages, std::vector<std::size_t> lags,
                    double threshold, exec::Executor& executor);

    // Adds frame `index`; frames must come in order. windows: each bead's window in this frame
    // (DensityProfile::add), or empty when the frame holds no slab.
    void add(std::size_t index, const io::Frame& frame, std::span<const std::uint8_t> windows);

    [[nodiscard]] const std::vector<Row>& rows() const noexcept { return rows_; }

private:
    struct Snapshot {
        std::size_t index = 0;
        std::uint64_t step = 0;
        double time = 0.0;
        std::array<double, 3> box{};
        std::array<std::vector<double>, 3> position;  // planes x, y, z, wrapped into [0, box)
        std::vector<std::uint8_t> dense;               // per bead: 1 in the dense window
    };
    struct Counts {
        std::uint64_t pairs = 0;
        std::uint64_t close = 0;
        double squares = 0.0;
        std::uint64_t dense_pairs = 0;
        std::uint64_t dense_close = 0;
        double dense_squares = 0.0;
    };

    [[nodiscard]] Snapshot snapshot_of(std::size_t index, const io::Frame& frame,
                                       std::span<const std::uint8_t> windows) const;
    [[nodiscard]] Row compare(const Snapshot& origin, const Snapshot& now);
    // The pairs (i, j > i) of bead i.
    void scan(const Snapshot& origin, const Snapshot& now, std::size_t i, Counts& counts) const noexcept;

    std::size_t beads_;
    std::vector<std::uint8_t> bonded_next_;  // per bead i: 1 when bead i + 1 is bonded to it
    std::vector<std::size_t> ages_;
    std::vector<std::size_t> lags_;
    double threshold_;
    exec::Executor* executor_;
    std::size_t next_age_ = 0;
    std::vector<Snapshot> kept_;
    std::vector<Row> rows_;
};

// Where a decaying overlap first reaches 1/e: the tau_c of a stretched exponential exp[-(tau / tau_c)^beta], for
// any beta (Takaki and Thirumalai fit one with beta fixed). Between the last lag above 1/e and the first at or
// below it, y = ln(-ln F) is interpolated linearly in ln tau, which is exact for a stretched exponential; F itself
// is, when one of the two is 1 or 0.
struct Crossing {
    enum class Status { kFound, kBeyondLastLag, kBeforeFirstLag, kNoData };
    double tau = std::numeric_limits<double>::quiet_NaN();
    Status status = Status::kNoData;
};

// lags (> 0, increasing) and the overlaps there; NaN overlaps give kNoData.
[[nodiscard]] Crossing relaxation_time(std::span<const double> lags, std::span<const double> overlaps);

[[nodiscard]] const char* status_name(Crossing::Status status) noexcept;

}  // namespace mnemo::analysis

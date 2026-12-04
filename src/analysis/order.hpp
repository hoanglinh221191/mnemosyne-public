#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "io/frame_codec.hpp"
#include "model/topology.hpp"
#include "rng/pcg32.hpp"

namespace mnemo::analysis {

// Largest eigenvalue of a symmetric 3x3 matrix given as xx, yy, zz, xy, xz, yz.
[[nodiscard]] double largest_eigenvalue(const std::array<double, 6>& m) noexcept;

// Adds t t - I/3 to q (xx, yy, zz, xy, xz, yz).
void add_order(std::array<double, 6>& q, const std::array<double, 3>& t) noexcept;

// lambda_max of Q = q / n, with q the sum of t t - I/3 over n directions.
[[nodiscard]] double lambda_of_sum(std::array<double, 6> q, std::size_t n) noexcept;

// What the largest eigenvalue of Q = <t t - I/3> shows without any order: its mean over n independent
// isotropic unit vectors, by Monte Carlo with a seed fixed per n, so that it depends on n alone. It falls
// from 2/3 at n = 1 roughly as 1/sqrt(n); plan v02 asks for Q to be read against it.
class IsotropicBaseline {
public:
    [[nodiscard]] double operator()(std::size_t n);

private:
    std::vector<double> cache_;  // NaN until computed
};

// Order in one frame (plan v02, section 7, "order"):
//  - s, the fraction of O motifs, and the O-O edges;
//  - O ladders: the components of the graph of O-O edges. With two partners per motif each is an open path
//    or a closed ring. For the open ones of two or more motifs: length, straightness (mean of
//    -e_prev . e_next over the interior motifs, from the sticker separations; 1 when straight, as U_3
//    favours), the distinct chains they join, and their ends: blocked when the end motif's other partner is
//    a D motif, free when that slot is empty;
//  - Q from unit motif directions t (first to last bead): over all O motifs, and around every O motif over
//    the O motifs whose stickers lie within `radius`, with the isotropic baseline for the same counts and
//    the mean count of that neighbourhood (the local O density the plan asks to report alongside Q);
//  - Q over every motif, D and O: the orientation the backbone itself carries. The lattice start lays the
//    chains along rows, so it starts near 2/3; a melt fit to start stickers from has it at its baseline.
struct OrderRow {
    std::uint64_t step = 0;
    double time = 0.0;
    std::size_t o_motifs = 0;
    double s = 0.0;
    std::size_t oo_edges = 0;
    std::size_t singlets = 0;  // O motifs without an O-O edge
    std::size_t ladders = 0;   // open, two or more motifs
    std::size_t rings = 0;
    double mean_length = 0.0;
    std::size_t max_length = 0;
    double straightness = 0.0;  // NaN without an interior motif
    double chains_per_ladder = 0.0;
    std::size_t blocked_ends = 0;
    std::size_t free_ends = 0;
    double lambda_global = 0.0;
    double lambda_global_baseline = 0.0;
    double lambda_local = 0.0;
    double lambda_local_baseline = 0.0;
    double local_o_count = 0.0;
    double lambda_all = 0.0;  // every motif
    double lambda_all_baseline = 0.0;
};

// Ladders by length in one frame: open[n] and rings[n] count those of n motifs.
struct LadderLengths {
    std::vector<std::size_t> open;
    std::vector<std::size_t> rings;
};

// A frame without a graph (a run without stickers) counts every motif as D.
[[nodiscard]] OrderRow order_of_frame(const model::Topology& topology, const io::Frame& frame, double radius,
                                      IsotropicBaseline& baseline, LadderLengths* lengths = nullptr);

}  // namespace mnemo::analysis

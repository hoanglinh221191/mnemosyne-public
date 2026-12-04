#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include "analysis/components.hpp"
#include "analysis/stress_acf.hpp"
#include "io/frame_codec.hpp"
#include "model/topology.hpp"

namespace mnemo::analysis {

// Step-strain response (docs/analysis.md, "Step strain"): pairs of branches +E and -E started from one checkpoint
// with the same seed, and the run they branched from, which goes on without strain.

// The lag bins: every row before 0.5 tau0 on its own (they carry the bond vibration, sampled every row, and serve
// the validation), then [0.5 2^k, 0.5 2^(k+1)) tau0 for k = 0, 1, ...
class StrainBins {
public:
    static constexpr std::size_t npos = static_cast<std::size_t>(-1);
    static constexpr double kFirstBin = 0.5;  // tau0

    // Rows `spacing` tau0 apart. Throws std::invalid_argument unless spacing > 0.
    explicit StrainBins(double spacing);

    [[nodiscard]] double spacing() const noexcept { return spacing_; }
    // Rows before kFirstBin, each its own bin: bins 0 ... single_rows() - 1.
    [[nodiscard]] std::size_t single_rows() const noexcept { return single_rows_; }
    // The bin of a lag (tau0 since the strain); npos for a negative lag. A lag within 1e-9 of it below a bin edge
    // counts as on the edge (lags are steps times dt, which can round just below).
    [[nodiscard]] std::size_t index(double lag) const noexcept;
    [[nodiscard]] bool single_row(std::size_t bin) const noexcept { return bin < single_rows_; }
    // The lags of a bin, [lo, hi) tau0; both are the row's own lag for a single row.
    [[nodiscard]] double lo(std::size_t bin) const noexcept;
    [[nodiscard]] double hi(std::size_t bin) const noexcept;

private:
    double spacing_ = 0.0;
    std::size_t single_rows_ = 0;
};

// One run along the axis a of a strain: N = P_aa - (P_bb + P_cc) / 2 of each stress row, without and with the DPD
// part, and the kinetic temperature of the row.
struct AxisSeries {
    std::vector<std::uint64_t> steps;
    std::vector<double> n;
    std::vector<double> n_dpd;
    std::vector<double> temperature;
};

// The rows of `series` along `axis` (0, 1, 2).
[[nodiscard]] AxisSeries axis_series(const StressSeries& series, int axis);

// One bin of one pair, from the rows the branches share in it (the run without strain too for G_even):
//   G = -(N+ - N-) / (6E),   G_dpd the same with the DPD part,   G_even = -[(N+ + N-) / 2 - N0] / (3E),
// N the mean over those rows. NaN where they share no row.
struct PairBinValue {
    static constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

    std::size_t rows = 0;       // shared by +E and -E
    std::size_t even_rows = 0;  // shared by all three
    double lag = kNan;          // the mean lag of the rows, tau0
    double n_plus = kNan;
    double n_minus = kNan;
    double n_zero = kNan;  // over the rows of G_even
    double g = kNan;
    double g_dpd = kNan;
    double g_even = kNan;
};

// The bins of one pair: `start_step` is the step of the strain, `dt` the time step and `hencky` E > 0 of the +E
// branch. Rows are matched by step; `zero` may be null. The result has a bin for every index up to the largest
// one with a shared row.
[[nodiscard]] std::vector<PairBinValue> pair_response(const StrainBins& bins, const AxisSeries& plus,
                                                      const AxisSeries& minus, const AxisSeries* zero,
                                                      std::uint64_t start_step, double dt, double hencky);

// The mean over pairs of one value per bin, values[pair][bin] (NaN or a short row: no value), and its bootstrap over
// replica labels: each of `resamples` resamples draws as many labels as there are, with replacement (rng::Pcg32 of
// `seed`), and averages the values of every pair of the labels it drew. The interval holds the 2.5 % and 97.5 %
// quantiles of the resampled means, se their standard deviation.
struct BinEstimate {
    static constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

    std::size_t pairs = 0;
    std::size_t replicas = 0;
    double mean = kNan;
    double low = kNan;
    double high = kNan;
    double se = kNan;
};
[[nodiscard]] std::vector<BinEstimate> bootstrap_bins(const std::vector<std::vector<double>>& values,
                                                      const std::vector<std::size_t>& labels, std::size_t resamples,
                                                      std::uint64_t seed);

// How an O-O ring winds around the periodic box of its frame: the minimum-image separations of consecutive stickers
// around it add up to (n_x L_x, n_y L_y, n_z L_z); a ring that winds (some n != 0) is a strand through the box, its
// own image. Zero for a component that is not a ring.
[[nodiscard]] std::array<int, 3> ring_winding(const model::Topology& topology, const io::Frame& frame,
                                              const OComponent& component);

}  // namespace mnemo::analysis

#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "exec/executor.hpp"

namespace mnemo::stats {

// Calibration slope b of a locked linear predictor eta: the Poisson fit y ~ exp(a + b eta) with one intercept,
// a profiled as ln(Y / sum exp(b eta)). The score in b is f(b) = sum y eta - Y m1(b), with m1 and m2 the weighted
// moments of eta under exp(b eta); Newton b <- b + f / (Y (m2 - m1^2)) from b = 1, stopping after the first step
// below 1e-12 in size (at most 100 steps). eta is centred before the sums.
inline constexpr double kSlopeTolerance = 1e-12;

// On rows, every sum a block_reduce: the same for any thread count.
[[nodiscard]] double slope_exact(std::span<const double> eta, std::span<const std::uint8_t> y, exec::Executor& executor);

// On bins of eta: bin j holds n_j rows (a weight, possibly fractional in a bootstrap) with eta sum es_j and y_j
// events; sum_y_eta is the exact sum of y eta over the rows. The bin mean es_j / n_j stands for eta of its rows in
// m1 and m2; bins with n_j = 0 are left out.
[[nodiscard]] double slope_binned(std::span<const double> n, std::span<const double> eta_sum, std::span<const double> y,
                                  double sum_y_eta);

// Quantile of type 7 (Hyndman and Fan; numpy's default): linear interpolation at position (N - 1) q of the sorted
// values. `values` is sorted in place. Throws std::invalid_argument when it is empty.
[[nodiscard]] double quantile7(std::vector<double>& values, double q);

}  // namespace mnemo::stats

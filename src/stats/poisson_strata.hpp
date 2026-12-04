#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "exec/executor.hpp"

namespace mnemo::stats {

// Rows of a Poisson model with one intercept per stratum: log mu_i = alpha_k(i) + x_i^T beta.
struct StrataRows {
    std::span<const std::uint8_t> stratum;      // k in [0, strata)
    std::span<const std::uint8_t> y;            // counts
    std::vector<std::span<const double>> x;     // p covariate columns, as long as stratum
    std::size_t strata = 9;
};

struct PoissonFit {
    std::vector<double> alpha;  // per stratum; -infinity where the stratum has no event
    std::vector<double> beta;   // p
    double loglik = 0.0;        // sum_i (y_i ln mu_i - mu_i), without ln y_i!
    std::size_t iterations = 0;
    std::vector<std::uint64_t> strata_rows;
    std::vector<std::uint64_t> strata_events;
};

// Maximum likelihood with the intercepts profiled out (docs/analysis.md, "-risk-fit"): for a given beta,
// alpha_k = ln(Y_k / S_k(beta)) with Y_k the events and S_k = sum_(i in k) exp(x_i^T beta), so that the profiled
// log-likelihood is l(beta) = sum_k Y_k ln(Y_k / S_k) + sum_i y_i x_i^T beta - sum_k Y_k. Newton from beta = 0 with
// the exact gradient g = sum_k (sum_(i in k) y_i x_i - Y_k m_k) and Hessian -sum_k Y_k C_k, where m_k and C_k are
// the mean and covariance of x in stratum k under the weights exp(x^T beta). Covariates are centred on their
// stratum mean before the sums, which leaves l, g and H unchanged and keeps C_k = E[x x^T] - m m^T from cancelling.
// Stops after the first step with max_j |step_j| < tolerance; alpha and l are then evaluated at the final beta.
// Every sum is a block_reduce, so the fit is the same for any thread count. Strata without events get alpha =
// -infinity and add nothing; with no event at all, beta is NaN, l = 0 and no step is taken. Throws
// std::invalid_argument for inconsistent columns, std::runtime_error when Newton does not converge within
// max_iterations or a sum is not finite.
[[nodiscard]] PoissonFit fit_poisson_strata(const StrataRows& rows, exec::Executor& executor,
                                            double tolerance = 1e-9, std::size_t max_iterations = 100);

}  // namespace mnemo::stats

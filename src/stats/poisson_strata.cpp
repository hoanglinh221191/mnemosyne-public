#include "stats/poisson_strata.hpp"

#include <array>
#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>

#include "stats/block_reduce.hpp"

namespace mnemo::stats {
namespace {

constexpr std::size_t kMaxTerms = 4;

// Solves h s = g for a small symmetric positive definite h (p x p, row-major) by Gaussian elimination with
// partial pivoting. Throws std::runtime_error when h is singular.
std::vector<double> solve_small(std::vector<double> h, std::vector<double> g, std::size_t p) {
    for (std::size_t col = 0; col < p; ++col) {
        std::size_t pivot = col;
        for (std::size_t r = col + 1; r < p; ++r) {
            if (std::abs(h[r * p + col]) > std::abs(h[pivot * p + col])) {
                pivot = r;
            }
        }
        if (!(std::abs(h[pivot * p + col]) > 0.0)) {
            throw std::runtime_error("Poisson fit: the Hessian is singular (a covariate is constant within strata)");
        }
        if (pivot != col) {
            for (std::size_t c = 0; c < p; ++c) {
                std::swap(h[col * p + c], h[pivot * p + c]);
            }
            std::swap(g[col], g[pivot]);
        }
        for (std::size_t r = col + 1; r < p; ++r) {
            const double f = h[r * p + col] / h[col * p + col];
            for (std::size_t c = col; c < p; ++c) {
                h[r * p + c] -= f * h[col * p + c];
            }
            g[r] -= f * g[col];
        }
    }
    std::vector<double> s(p, 0.0);
    for (std::size_t r = p; r-- > 0;) {
        double v = g[r];
        for (std::size_t c = r + 1; c < p; ++c) {
            v -= h[r * p + c] * s[c];
        }
        s[r] = v / h[r * p + r];
    }
    return s;
}

}  // namespace

PoissonFit fit_poisson_strata(const StrataRows& rows, exec::Executor& executor, double tolerance,
                              std::size_t max_iterations) {
    const std::size_t n = rows.stratum.size();
    const std::size_t p = rows.x.size();
    const std::size_t strata = rows.strata;
    if (rows.y.size() != n || strata == 0 || strata > 256 || p > kMaxTerms) {
        throw std::invalid_argument(std::format("Poisson fit: {} strata, {} terms, {} counts for {} rows", strata, p,
                                                rows.y.size(), n));
    }
    for (const std::span<const double>& column : rows.x) {
        if (column.size() != n) {
            throw std::invalid_argument("Poisson fit: a covariate column of another length");
        }
    }

    // Counts, events and covariate sums per stratum: the centres.
    const std::size_t w1 = 2 + p;
    const std::vector<double> first = block_reduce(n, strata * w1, executor, [&](std::size_t begin, std::size_t end, double* acc) {
        for (std::size_t i = begin; i < end; ++i) {
            const std::size_t k = rows.stratum[i];
            if (k >= strata) {
                throw std::invalid_argument(std::format("Poisson fit: stratum {} of {}", k, strata));
            }
            double* a = acc + k * w1;
            a[0] += 1.0;
            a[1] += rows.y[i];
            for (std::size_t j = 0; j < p; ++j) {
                a[2 + j] += rows.x[j][i];
            }
        }
    });
    PoissonFit fit;
    fit.strata_rows.resize(strata);
    fit.strata_events.resize(strata);
    std::vector<double> events(strata);
    std::vector<double> centre(strata * kMaxTerms, 0.0);
    double total_events = 0.0;
    for (std::size_t k = 0; k < strata; ++k) {
        fit.strata_rows[k] = static_cast<std::uint64_t>(first[k * w1]);
        fit.strata_events[k] = static_cast<std::uint64_t>(first[k * w1 + 1]);
        events[k] = first[k * w1 + 1];
        total_events += events[k];
        for (std::size_t j = 0; j < p; ++j) {
            centre[k * kMaxTerms + j] = first[k * w1] > 0.0 ? first[k * w1 + 2 + j] / first[k * w1] : 0.0;
        }
    }
    const auto centred = [&](std::size_t i, std::size_t k, std::array<double, kMaxTerms>& xc) {
        for (std::size_t j = 0; j < p; ++j) {
            xc[j] = rows.x[j][i] - centre[k * kMaxTerms + j];
        }
    };
    if (p > 0 && !(total_events > 0.0)) {
        fit.alpha.assign(strata, -std::numeric_limits<double>::infinity());
        fit.beta.assign(p, std::numeric_limits<double>::quiet_NaN());
        return fit;
    }
    if (p == 0) {
        fit.alpha.assign(strata, -std::numeric_limits<double>::infinity());
        for (std::size_t k = 0; k < strata; ++k) {
            if (events[k] > 0.0) {
                fit.alpha[k] = std::log(events[k] / first[k * w1]);
                fit.loglik += events[k] * fit.alpha[k];
            }
        }
        fit.loglik -= total_events;
        return fit;
    }

    // sum_i y_i x'_i, constant over the iterations.
    std::vector<double> gy(p, 0.0);
    {
        const std::vector<double> s = block_reduce(n, p, executor, [&](std::size_t begin, std::size_t end, double* acc) {
            std::array<double, kMaxTerms> xc{};
            for (std::size_t i = begin; i < end; ++i) {
                if (rows.y[i] == 0) {
                    continue;
                }
                centred(i, rows.stratum[i], xc);
                for (std::size_t j = 0; j < p; ++j) {
                    acc[j] += rows.y[i] * xc[j];
                }
            }
        });
        gy = s;
    }

    // Per stratum at beta: S = sum e, T_j = sum x'_j e, Q_jl = sum x'_j x'_l e (j <= l), e = exp(x'^T beta).
    const std::size_t nq = p * (p + 1) / 2;
    const std::size_t w2 = 1 + p + nq;
    const auto moments = [&](const std::vector<double>& beta) {
        return block_reduce(n, strata * w2, executor, [&](std::size_t begin, std::size_t end, double* acc) {
            std::array<double, kMaxTerms> xc{};
            for (std::size_t i = begin; i < end; ++i) {
                const std::size_t k = rows.stratum[i];
                centred(i, k, xc);
                double t = 0.0;
                for (std::size_t j = 0; j < p; ++j) {
                    t += xc[j] * beta[j];
                }
                const double e = std::exp(t);
                double* a = acc + k * w2;
                a[0] += e;
                std::size_t q = 1 + p;
                for (std::size_t j = 0; j < p; ++j) {
                    a[1 + j] += xc[j] * e;
                    for (std::size_t l = j; l < p; ++l) {
                        a[q++] += xc[j] * xc[l] * e;
                    }
                }
            }
        });
    };

    std::vector<double> beta(p, 0.0);
    bool converged = false;
    for (std::size_t it = 1; it <= max_iterations; ++it) {
        const std::vector<double> m = moments(beta);
        std::vector<double> g = gy;
        std::vector<double> h(p * p, 0.0);
        for (std::size_t k = 0; k < strata; ++k) {
            if (!(events[k] > 0.0)) {
                continue;
            }
            const double* a = m.data() + k * w2;
            const double s = a[0];
            if (!(s > 0.0) || !std::isfinite(s)) {
                throw std::runtime_error(std::format("Poisson fit: the weight sum of stratum {} is {}", k, s));
            }
            std::array<double, kMaxTerms> mean{};
            for (std::size_t j = 0; j < p; ++j) {
                mean[j] = a[1 + j] / s;
                g[j] -= events[k] * mean[j];
            }
            std::size_t q = 1 + p;
            for (std::size_t j = 0; j < p; ++j) {
                for (std::size_t l = j; l < p; ++l) {
                    const double c = a[q++] / s - mean[j] * mean[l];
                    h[j * p + l] += events[k] * c;
                    if (l != j) {
                        h[l * p + j] += events[k] * c;
                    }
                }
            }
        }
        const std::vector<double> step = solve_small(h, g, p);
        double largest = 0.0;
        for (std::size_t j = 0; j < p; ++j) {
            if (!std::isfinite(step[j])) {
                throw std::runtime_error("Poisson fit: a Newton step is not finite");
            }
            beta[j] += step[j];
            largest = std::max(largest, std::abs(step[j]));
        }
        fit.iterations = it;
        if (largest < tolerance) {
            converged = true;
            break;
        }
    }
    if (!converged) {
        throw std::runtime_error(std::format("Poisson fit: Newton did not converge in {} steps", max_iterations));
    }
    const std::vector<double> m = moments(beta);
    fit.beta = beta;
    fit.alpha.assign(strata, -std::numeric_limits<double>::infinity());
    double shift = 0.0;
    for (std::size_t j = 0; j < p; ++j) {
        shift += gy[j] * beta[j];
    }
    fit.loglik = shift - total_events;
    for (std::size_t k = 0; k < strata; ++k) {
        if (!(events[k] > 0.0)) {
            continue;
        }
        const double s = m[k * w2];
        double cb = 0.0;
        for (std::size_t j = 0; j < p; ++j) {
            cb += centre[k * kMaxTerms + j] * beta[j];
        }
        const double profiled = std::log(events[k] / s);
        fit.alpha[k] = profiled - cb;
        fit.loglik += events[k] * profiled;
    }
    return fit;
}

}  // namespace mnemo::stats

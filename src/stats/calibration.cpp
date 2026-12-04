#include "stats/calibration.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "stats/block_reduce.hpp"

namespace mnemo::stats {

double slope_exact(std::span<const double> eta, std::span<const std::uint8_t> y, exec::Executor& executor) {
    if (eta.size() != y.size()) {
        throw std::invalid_argument("calibration slope: eta and y differ in length");
    }
    // Centre c (mean of eta), Y, sum y (eta - c), and the range of eta for the exponent shift.
    const std::vector<double> base = block_reduce(eta.size(), 2, executor, [&](std::size_t begin, std::size_t end, double* acc) {
        for (std::size_t i = begin; i < end; ++i) {
            acc[0] += eta[i];
            acc[1] += y[i];
        }
    });
    if (!(base[1] > 0.0)) {
        throw std::invalid_argument("calibration slope: no event");
    }
    const double c = base[0] / static_cast<double>(eta.size());
    const double events = base[1];
    double lo = std::numeric_limits<double>::infinity();
    double hi = -std::numeric_limits<double>::infinity();
    for (const double v : eta) {
        lo = std::min(lo, v - c);
        hi = std::max(hi, v - c);
    }
    const std::vector<double> sye_v = block_reduce(eta.size(), 1, executor, [&](std::size_t begin, std::size_t end, double* acc) {
        for (std::size_t i = begin; i < end; ++i) {
            acc[0] += y[i] * (eta[i] - c);
        }
    });
    const double sye = sye_v[0];
    double b = 1.0;
    for (int it = 0; it < 100; ++it) {
        const double shift = std::max(b * lo, b * hi);
        const std::vector<double> m = block_reduce(eta.size(), 3, executor, [&](std::size_t begin, std::size_t end, double* acc) {
            for (std::size_t i = begin; i < end; ++i) {
                const double e = eta[i] - c;
                const double wgt = std::exp(b * e - shift);
                acc[0] += wgt;
                acc[1] += wgt * e;
                acc[2] += wgt * e * e;
            }
        });
        const double m1 = m[1] / m[0];
        const double m2 = m[2] / m[0];
        const double step = (sye - events * m1) / (events * (m2 - m1 * m1));
        b += step;
        if (!std::isfinite(b)) {
            throw std::runtime_error("calibration slope: Newton diverged");
        }
        if (std::abs(step) < kSlopeTolerance) {
            break;
        }
    }
    return b;
}

double slope_binned(std::span<const double> n, std::span<const double> eta_sum, std::span<const double> y,
                    double sum_y_eta) {
    if (eta_sum.size() != n.size() || y.size() != n.size()) {
        throw std::invalid_argument("calibration slope: bins of different lengths");
    }
    std::vector<double> count;
    std::vector<double> mean;
    double events = 0.0;
    double weight = 0.0;
    double weighted = 0.0;
    for (std::size_t j = 0; j < n.size(); ++j) {
        events += y[j];
        if (n[j] > 0.0) {
            count.push_back(n[j]);
            mean.push_back(eta_sum[j] / n[j]);
            weight += n[j];
            weighted += eta_sum[j];
        }
    }
    if (!(events > 0.0) || count.empty()) {
        throw std::invalid_argument("calibration slope: no event");
    }
    const double c = weighted / weight;
    double lo = std::numeric_limits<double>::infinity();
    double hi = -std::numeric_limits<double>::infinity();
    for (double& v : mean) {
        v -= c;
        lo = std::min(lo, v);
        hi = std::max(hi, v);
    }
    const double sye = sum_y_eta - events * c;
    double b = 1.0;
    for (int it = 0; it < 100; ++it) {
        const double shift = std::max(b * lo, b * hi);
        double z = 0.0;
        double s1 = 0.0;
        double s2 = 0.0;
        for (std::size_t j = 0; j < count.size(); ++j) {
            const double wgt = count[j] * std::exp(b * mean[j] - shift);
            z += wgt;
            s1 += wgt * mean[j];
            s2 += wgt * mean[j] * mean[j];
        }
        const double m1 = s1 / z;
        const double m2 = s2 / z;
        const double step = (sye - events * m1) / (events * (m2 - m1 * m1));
        b += step;
        if (!std::isfinite(b)) {
            throw std::runtime_error("calibration slope: Newton diverged");
        }
        if (std::abs(step) < kSlopeTolerance) {
            break;
        }
    }
    return b;
}

double quantile7(std::vector<double>& values, double q) {
    if (values.empty()) {
        throw std::invalid_argument("quantile of no value");
    }
    std::sort(values.begin(), values.end());
    const double h = static_cast<double>(values.size() - 1) * q;
    const auto lo = static_cast<std::size_t>(std::floor(h));
    if (lo + 1 >= values.size()) {
        return values.back();
    }
    const double t = h - static_cast<double>(lo);
    const double a = values[lo];
    const double d = values[lo + 1] - a;
    // numpy's lerp: from the lower value below t = 1/2, from the upper one above.
    return t >= 0.5 ? values[lo + 1] - d * (1.0 - t) : a + d * t;
}

}  // namespace mnemo::stats

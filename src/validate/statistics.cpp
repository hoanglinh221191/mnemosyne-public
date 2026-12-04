#include "validate/statistics.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace mnemo::validate {
namespace {

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

}  // namespace

void UnitTable::add(std::span<const double> row) {
    if (row.size() != columns_) {
        throw std::invalid_argument("a unit row does not have the table's column count");
    }
    values_.insert(values_.end(), row.begin(), row.end());
}

void UnitTable::append(const UnitTable& other) {
    if (other.columns_ != columns_) {
        throw std::invalid_argument("tables with different columns cannot be joined");
    }
    values_.insert(values_.end(), other.values_.begin(), other.values_.end());
}

std::vector<double> UnitTable::means() const {
    std::vector<double> sums(columns_, 0.0);
    for (std::size_t unit = 0; unit < units(); ++unit) {
        for (std::size_t column = 0; column < columns_; ++column) {
            sums[column] += values_[unit * columns_ + column];
        }
    }
    for (double& sum : sums) {
        sum = units() > 0 ? sum / static_cast<double>(units()) : kNan;
    }
    return sums;
}

UnitTable UnitTable::merged(std::size_t group) const {
    if (group == 0 || units() % group != 0) {
        throw std::invalid_argument("the units of a table do not split into whole groups");
    }
    UnitTable out(columns_);
    std::vector<double> sums(columns_);
    for (std::size_t first = 0; first < units(); first += group) {
        std::fill(sums.begin(), sums.end(), 0.0);
        for (std::size_t unit = first; unit < first + group; ++unit) {
            for (std::size_t column = 0; column < columns_; ++column) {
                sums[column] += values_[unit * columns_ + column];
            }
        }
        for (double& sum : sums) {
            sum /= static_cast<double>(group);
        }
        out.add(sums);
    }
    return out;
}

Interval jackknife(const std::vector<const UnitTable*>& tables, const Estimator& f, double level) {
    std::vector<std::vector<double>> means;
    for (const UnitTable* table : tables) {
        means.push_back(table->means());
    }
    Interval interval;
    interval.value = f(means);
    double variance = 0.0;
    double dof_denominator = 0.0;
    std::vector<double> left_out;
    for (std::size_t t = 0; t < tables.size(); ++t) {
        const UnitTable& table = *tables[t];
        const std::size_t n = table.units();
        if (n < 2) {
            return interval;
        }
        const std::vector<double> full = means[t];
        const auto count = static_cast<double>(n);
        left_out.resize(n);
        for (std::size_t unit = 0; unit < n; ++unit) {
            const std::span<const double> row = table.row(unit);
            for (std::size_t column = 0; column < full.size(); ++column) {
                means[t][column] = (count * full[column] - row[column]) / (count - 1.0);
            }
            left_out[unit] = f(means);
            if (!std::isfinite(left_out[unit])) {
                return interval;
            }
        }
        means[t] = full;
        double average = 0.0;
        for (const double value : left_out) {
            average += value / count;
        }
        double sum = 0.0;
        for (const double value : left_out) {
            sum += (value - average) * (value - average);
        }
        const double table_variance = (count - 1.0) / count * sum;
        variance += table_variance;
        dof_denominator += table_variance * table_variance / (count - 1.0);
    }
    interval.se = std::sqrt(variance);
    interval.dof = dof_denominator > 0.0 ? variance * variance / dof_denominator
                                         : std::numeric_limits<double>::infinity();
    const double half = student_quantile(0.5 * (1.0 + level), interval.dof) * interval.se;
    interval.low = interval.value - half;
    interval.high = interval.value + half;
    return interval;
}

double normal_quantile(double p) {
    if (!(p > 0.0 && p < 1.0)) {
        throw std::invalid_argument("a normal quantile needs p in (0, 1)");
    }
    // P. J. Acklam's coefficients.
    constexpr double a[] = {-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
                            1.383577518672690e+02,  -3.066479806614716e+01, 2.506628277459239e+00};
    constexpr double b[] = {-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
                            6.680131188771972e+01,  -1.328068155288572e+01};
    constexpr double c[] = {-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
                            -2.549732539343734e+00, 4.374664141464968e+00,  2.938163982698783e+00};
    constexpr double d[] = {7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
                            3.754408661907416e+00};
    constexpr double low = 0.02425;
    if (p < low) {
        const double q = std::sqrt(-2.0 * std::log(p));
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
               ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
    }
    if (p > 1.0 - low) {
        return -normal_quantile(1.0 - p);
    }
    const double q = p - 0.5;
    const double r = q * q;
    return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
           (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0);
}

double student_quantile(double p, double df) {
    if (!(df >= 1.0)) {
        throw std::invalid_argument("a t quantile needs at least one degree of freedom");
    }
    if (df == 1.0) {
        return std::tan(std::numbers::pi * (p - 0.5));
    }
    if (df == 2.0) {
        return (2.0 * p - 1.0) / std::sqrt(2.0 * p * (1.0 - p));
    }
    const double x = normal_quantile(p);
    const double x2 = x * x;
    const double x3 = x2 * x;
    const double x5 = x3 * x2;
    const double x7 = x5 * x2;
    const double x9 = x7 * x2;
    const double g1 = (x3 + x) / 4.0;
    const double g2 = (5.0 * x5 + 16.0 * x3 + 3.0 * x) / 96.0;
    const double g3 = (3.0 * x7 + 19.0 * x5 + 17.0 * x3 - 15.0 * x) / 384.0;
    const double g4 = (79.0 * x9 + 776.0 * x7 + 1482.0 * x5 - 1920.0 * x3 - 945.0 * x) / 92160.0;
    return x + g1 / df + g2 / (df * df) + g3 / (df * df * df) + g4 / (df * df * df * df);
}

Interval paired_relative_change(std::span<const double> a, std::span<const double> b, double level) {
    if (a.size() != b.size() || a.size() < 2) {
        throw std::invalid_argument("a paired change needs two equal samples of at least two pairs");
    }
    const auto n = static_cast<double>(a.size());
    double mean_difference = 0.0;
    double mean_b = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        mean_difference += a[i] - b[i];
        mean_b += b[i];
    }
    mean_difference /= n;
    mean_b /= n;
    double variance = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        const double deviation = a[i] - b[i] - mean_difference;
        variance += deviation * deviation;
    }
    variance /= n - 1.0;
    const double half = student_quantile(0.5 * (1.0 + level), n - 1.0) * std::sqrt(variance / n);
    const double scale = std::abs(mean_b);
    return {mean_difference / scale, (mean_difference - half) / scale, (mean_difference + half) / scale,
            std::sqrt(variance / n) / scale, n - 1.0};
}

std::string_view verdict_name(Verdict verdict) noexcept {
    switch (verdict) {
    case Verdict::kPass:
        return "pass";
    case Verdict::kFail:
        return "FAIL";
    case Verdict::kInconclusive:
        return "inconclusive";
    case Verdict::kUnderpowered:
        return "underpowered";
    }
    return "?";
}

Verdict equivalence(const Interval& interval, double margin) noexcept {
    if (!std::isfinite(interval.low) || !std::isfinite(interval.high)) {
        return Verdict::kInconclusive;
    }
    if (interval.low > margin || interval.high < -margin) {
        return Verdict::kFail;
    }
    if (0.5 * (interval.high - interval.low) > margin) {
        return Verdict::kUnderpowered;
    }
    if (interval.low > -margin && interval.high < margin) {
        return Verdict::kPass;
    }
    return Verdict::kInconclusive;
}

Verdict agreement(const Interval& deviation, double precision) noexcept {
    if (!std::isfinite(deviation.low) || !std::isfinite(deviation.high)) {
        return Verdict::kInconclusive;
    }
    if (deviation.low > precision || deviation.high < -precision) {
        return Verdict::kFail;
    }
    if (0.5 * (deviation.high - deviation.low) > precision) {
        return Verdict::kUnderpowered;
    }
    return deviation.low > 0.0 || deviation.high < 0.0 ? Verdict::kFail : Verdict::kPass;
}

}  // namespace mnemo::validate

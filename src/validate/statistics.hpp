#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <span>
#include <string_view>
#include <vector>

namespace mnemo::validate {

// Rows of numbers, one per statistical unit: a replica of a run, or a batch of reference samples. Estimators
// take the column means over the units, and the jackknife leaves out whole units, so units must be
// independent: replicas are by construction (each has its own seed and start), and so are reference batches
// that draw every random number they use themselves. Blocks of one run are not, whatever their length.
class UnitTable {
public:
    explicit UnitTable(std::size_t columns = 0) : columns_(columns) {}

    void add(std::span<const double> row);
    // Appends the units of a table with the same columns.
    void append(const UnitTable& other);

    [[nodiscard]] std::size_t columns() const noexcept { return columns_; }
    [[nodiscard]] std::size_t units() const noexcept { return columns_ == 0 ? 0 : values_.size() / columns_; }
    [[nodiscard]] std::span<const double> row(std::size_t unit) const noexcept {
        return {values_.data() + unit * columns_, columns_};
    }
    [[nodiscard]] std::vector<double> means() const;
    // Consecutive groups of `group` units averaged into one: the blocks of each replica into the replica.
    // Throws std::invalid_argument when the units do not split into whole groups.
    [[nodiscard]] UnitTable merged(std::size_t group) const;

private:
    std::size_t columns_;
    std::vector<double> values_;
};

struct Interval {
    double value = std::numeric_limits<double>::quiet_NaN();
    double low = std::numeric_limits<double>::quiet_NaN();
    double high = std::numeric_limits<double>::quiet_NaN();
    double se = std::numeric_limits<double>::quiet_NaN();   // the standard error, where the interval has one
    double dof = std::numeric_limits<double>::quiet_NaN();  // and its degrees of freedom
};

// f receives the column means of each table, in the order the tables were given.
using Estimator = std::function<double(const std::vector<std::vector<double>>& means)>;

// value = f(column means of every table), with the delete-one-unit jackknife standard error: within each
// table the units are left out one at a time, the other tables kept whole, and the variances of the tables
// add since they are independent. [low, high] = value -+ t se at `level` (two-sided), with Student's t at the
// Welch-Satterthwaite degrees of freedom sum(v_t)^2 / sum(v_t^2 / (n_t - 1)), n - 1 for one table. For a mean
// the standard error is the classical s / sqrt(n). The interval is NaN (the value alone) when a table has
// fewer than two units or f is not finite with a unit left out.
[[nodiscard]] Interval jackknife(const std::vector<const UnitTable*>& tables, const Estimator& f, double level);

// The standard normal quantile (Acklam's rational approximation, relative error below 1.2e-9).
[[nodiscard]] double normal_quantile(double p);
// Student's t quantile with df degrees of freedom: exact for df = 1 and 2, otherwise the Cornish-Fisher
// expansion (Abramowitz and Stegun 26.7.5, four terms), within 4e-3 of the exact value at df = 3 and 1e-3 at
// df >= 4 for the 95 % and 97.5 % points.
[[nodiscard]] double student_quantile(double p, double df);

// The paired relative change mean(a - b) / mean(b), with the two-sided t interval at `level` of mean(a - b)
// divided by mean(b). Pairs share a start (the same replica), so their difference cancels what they share.
[[nodiscard]] Interval paired_relative_change(std::span<const double> a, std::span<const double> b, double level);

// kUnderpowered: the interval is wider than the criterion's tolerance, so the run cannot decide it; it is
// reported, not judged.
enum class Verdict { kPass, kFail, kInconclusive, kUnderpowered };

[[nodiscard]] std::string_view verdict_name(Verdict verdict) noexcept;

// Equivalence (two one-sided tests when the interval is the 90 % one): fail when the interval lies wholly
// outside [-margin, margin]; underpowered when its half-width exceeds the margin, so that it can never pass;
// pass when it lies inside (-margin, margin); inconclusive otherwise.
[[nodiscard]] Verdict equivalence(const Interval& interval, double margin) noexcept;

// Agreement with a reference that is exact up to its statistical error: fail when the interval of the
// deviation lies wholly outside [-precision, precision] (a deviation beyond the tolerance, at any width);
// underpowered when its half-width exceeds `precision`; otherwise fail when it excludes 0, pass when it
// holds 0.
[[nodiscard]] Verdict agreement(const Interval& deviation, double precision) noexcept;

}  // namespace mnemo::validate

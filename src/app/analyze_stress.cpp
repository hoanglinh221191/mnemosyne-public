// The stress part of -analyze: G(t) of a stationary stretch of stress.mnm (docs/analysis.md, "Stress").
#include "app/analyze_stress.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <fstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "analysis/stress_acf.hpp"

namespace mnemo::app {
namespace {

std::string number(double value) { return std::isnan(value) ? std::string("nan") : std::format("{:.10g}", value); }

// Mean and standard error of values[first, last) from 10 consecutive blocks (nan when too short).
std::pair<double, double> block_mean(const std::vector<double>& values, std::size_t first, std::size_t last) {
    constexpr std::size_t kBlocks = 10;
    const std::size_t per = (last - first) / kBlocks;
    if (per == 0) {
        return {std::nan(""), std::nan("")};
    }
    std::vector<double> means(kBlocks, 0.0);
    for (std::size_t b = 0; b < kBlocks; ++b) {
        for (std::size_t i = 0; i < per; ++i) {
            means[b] += values[first + b * per + i] / static_cast<double>(per);
        }
    }
    double mean = 0.0;
    for (const double m : means) {
        mean += m / static_cast<double>(kBlocks);
    }
    double variance = 0.0;
    for (const double m : means) {
        variance += (m - mean) * (m - mean) / static_cast<double>(kBlocks - 1);
    }
    return {mean, std::sqrt(variance / static_cast<double>(kBlocks))};
}

}  // namespace

std::string analyze_stress(const std::filesystem::path& dir, const std::filesystem::path& out,
                           const cli::Options& options) {
    const std::filesystem::path path = dir / "stress.mnm";
    if (!std::filesystem::exists(path)) {
        return {};
    }
    std::string stop;
    const analysis::StressSeries series = analysis::read_stress_series(path, stop);
    // The stretch starts -stress-skip after the first row. A run's first row is left out: its DPD part averages
    // no step.
    std::size_t first = 0;
    while (first < series.rows() &&
           (series.times[first] - series.times.front() < options.stress_skip || series.dpd_steps[first] == 0)) {
        ++first;
    }
    const std::size_t last = series.rows();
    if (last < first + 3) {
        return std::format("# stress: {} rows, {} of them after -stress-skip: too few for G(t), no stress_acf.csv",
                           series.rows(), last - std::min(first, last));
    }
    const double row_time = static_cast<double>(series.steps[first + 1] - series.steps[first]) * series.dt;
    std::size_t max_lag = options.stress_lag > 0.0 ? static_cast<std::size_t>(std::llround(options.stress_lag / row_time))
                                                   : (last - first) / 4;
    max_lag = std::clamp<std::size_t>(max_lag, 1, last - first - 1);
    const std::vector<analysis::RelaxationRow> rows = analysis::stress_relaxation(series, first, last, max_lag);

    std::ofstream csv(out / "stress_acf.csv");
    if (!csv) {
        throw std::runtime_error(std::format("cannot write {}", (out / "stress_acf.csv").string()));
    }
    csv << "lag_steps,lag_time,origins,g,integral,g_no_dpd,integral_no_dpd\n";
    for (const analysis::RelaxationRow& row : rows) {
        csv << std::format("{},{},{},{},{},{},{}\n", row.lag_steps, number(row.lag_time), row.origins, number(row.g),
                           number(row.integral), number(row.g_no_dpd), number(row.integral_no_dpd));
    }

    const auto [pressure, pressure_error] = block_mean(series.pressure, first, last);
    const analysis::RelaxationRow& longest = rows.back();
    std::string summary = std::format(
        "stress: {} rows; G(t) over {:.6g}..{:.6g} tau0 ({} rows, assumed stationary), mean pressure {:.6g} +- {:.2g}\n"
        "  G(0) {:.6g}, {:.6g} without DPD; integral to {:.6g} tau0 {:.6g}, {:.6g} without DPD; to {}",
        series.rows(), series.times[first], series.times[last - 1], last - first, pressure, pressure_error,
        rows.front().g, rows.front().g_no_dpd, longest.lag_time, longest.integral, longest.integral_no_dpd,
        (out / "stress_acf.csv").string());

    // In a stationary isotropic liquid every traceless component averages to zero, and G(t) holds only their
    // fluctuations. A mean away from zero adds its square at every lag: the stretch is not stationary (a lattice
    // start's alignment still relaxing, a quench), or too short for the slowest relaxation. Warned when the mean
    // lies 4 block errors from zero or its square is a tenth of the mean square or more (a drifting mean inflates
    // the block errors).
    constexpr std::array<std::string_view, 6> kNames{"P_xy", "P_xz", "P_yz", "N_xy", "N_xz", "N_yz"};
    std::vector<double> component(series.rows());
    for (std::size_t c = 0; c < kNames.size(); ++c) {
        double mean_square = 0.0;
        for (std::size_t i = first; i < last; ++i) {
            const std::array<double, 6>& p = series.total[i];
            const std::array<double, 6> traceless{p[3], p[4], p[5], p[0] - p[1], p[0] - p[2], p[1] - p[2]};
            component[i] = traceless[c];
            mean_square += component[i] * component[i] / static_cast<double>(last - first);
        }
        const auto [mean, error] = block_mean(component, first, last);
        if (std::abs(mean) > 4.0 * error || mean * mean > 0.1 * mean_square) {
            summary += std::format("\n# warning: {} averages {:.4g} +- {:.2g} over the stretch ({:.0f} % of its mean "
                                   "square), where a stationary isotropic liquid has 0: G(t) holds that mean squared "
                                   "at every lag. Start the stretch later (-stress-skip) or run longer.",
                                   kNames[c], mean, error, 100.0 * mean * mean / mean_square);
        }
    }
    if (!stop.empty()) {
        summary += std::format("\n# stress rows read up to {}", stop);
    }
    return summary;
}

}  // namespace mnemo::app

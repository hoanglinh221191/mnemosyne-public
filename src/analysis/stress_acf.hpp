#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <string>
#include <vector>

namespace mnemo::analysis {

// The rows of stress.mnm that the stress relaxation and the step-strain response need. Components are xx, yy, zz,
// xy, xz, yz of the pressure tensor P = -sigma; the products G(t) is made of do not depend on that sign.
struct StressSeries {
    std::vector<std::uint64_t> steps;
    std::vector<double> times;
    std::vector<std::uint64_t> dpd_steps;  // steps the DPD part averages; 0 for a run's first row
    std::vector<double> pressure;
    std::vector<std::array<double, 6>> total;   // P, the whole momentum flux
    std::vector<std::array<double, 6>> no_dpd;  // P without its DPD part: the kinetic and configurational parts
    std::vector<double> kinetic_trace;          // the trace of the kinetic part, sum_i m v_i^2 / V
    double volume = 0.0;
    double kt = 0.0;
    double dt = 0.0;                  // of the run, tau0
    double degrees_of_freedom = 0.0;  // of the kinetic temperature V kinetic_trace / dof: 3N - 3, 3N with Langevin

    [[nodiscard]] std::size_t rows() const noexcept { return steps.size(); }
    [[nodiscard]] double temperature(std::size_t row) const noexcept {
        return volume * kinetic_trace[row] / degrees_of_freedom;
    }
};

// Reads stress.mnm up to its last intact record (stop_reason then says why it ended early, if it did), keeping the
// rows whose step `keep` accepts (every row without it). Throws io::FormatError when the file is not a stress.mnm or
// lacks a column it needs.
[[nodiscard]] StressSeries read_stress_series(const std::filesystem::path& path, std::string& stop_reason,
                                              const std::function<bool(std::uint64_t)>& keep = {});

// One lag of the stress relaxation of a stationary stretch,
//   G(t) = (V / kT) [ (1/5) sum over ab = xy, xz, yz of <P_ab(0) P_ab(t)>
//                     + (1/30) sum over ab = xy, xz, yz of <N_ab(0) N_ab(t)> ],   N_ab = P_aa - P_bb,
// the average over the five independent components of the traceless stress (the three N_ab add up to zero, and
// their 1/30 weights make it the isotropic average), and over every time origin of the stretch. `integral` is
// the trapezoid integral of G from lag 0 to this lag over the lags listed.
struct RelaxationRow {
    std::uint64_t lag_rows = 0;
    std::uint64_t lag_steps = 0;
    double lag_time = 0.0;
    std::size_t origins = 0;
    double g = 0.0;  // from the whole momentum flux
    double integral = 0.0;
    double g_no_dpd = 0.0;  // without the DPD part
    double integral_no_dpd = 0.0;
};

// G(t) over the rows [first, last), which must be evenly spaced in steps, at lags of 0, 1, ..., 128 rows and then
// growing by 5 % from one to the next, up to max_lag rows (less than last - first). For a stationary isotropic
// liquid every traceless component averages to zero, and the products as they are estimate G(t) without bias.
// `centred` correlates the deviations from the stretch's means instead, for comparisons of stretches that are not
// stationary (a residual alignment would otherwise add its square at every lag). Throws std::invalid_argument for
// an empty stretch, uneven rows or a lag beyond it.
[[nodiscard]] std::vector<RelaxationRow> stress_relaxation(const StressSeries& series, std::size_t first,
                                                           std::size_t last, std::size_t max_lag,
                                                           bool centred = false);

}  // namespace mnemo::analysis

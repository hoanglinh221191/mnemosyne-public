#include "analysis/stress_acf.hpp"

#include <bit>
#include <charconv>
#include <cmath>
#include <format>
#include <optional>
#include <stdexcept>
#include <string_view>

#include "analysis/run_reader.hpp"
#include "io/energy_codec.hpp"
#include "io/record.hpp"
#include "io/text.hpp"
#include "stress/rows.hpp"

namespace mnemo::analysis {
namespace {

double positive_key(std::string_view text, std::string_view key, const std::filesystem::path& path) {
    const std::string value = io::field_value(text, key);
    double number = 0.0;
    const std::from_chars_result result = std::from_chars(value.data(), value.data() + value.size(), number);
    if (value.empty() || result.ec != std::errc{} || result.ptr != value.data() + value.size() || !(number > 0.0)) {
        throw io::FormatError(std::format("{}: the FILE record has no valid {}", path.string(), key));
    }
    return number;
}

// The five components of the traceless stress G(t) averages, with their weights: the shear components, and the
// three normal-stress differences (which add up to zero).
std::array<double, 6> traceless_components(const std::array<double, 6>& p) noexcept {
    return {p[3], p[4], p[5], p[0] - p[1], p[0] - p[2], p[1] - p[2]};
}

constexpr std::array<double, 6> kWeights{1.0 / 5.0, 1.0 / 5.0, 1.0 / 5.0, 1.0 / 30.0, 1.0 / 30.0, 1.0 / 30.0};

}  // namespace

StressSeries read_stress_series(const std::filesystem::path& path, std::string& stop_reason,
                                const std::function<bool(std::uint64_t)>& keep) {
    std::string file_text;
    {
        io::RecordReader head(path);
        if (const std::optional<io::Record> file = head.next(); file && file->kind == io::RecordKind::kFile) {
            file_text = std::string(io::as_text(file->payload));
        }
    }
    io::RecordReader reader(path);
    const RunInfo info = read_run_info(reader, path, "stress");  // checks the FILE record and the role
    StressSeries series;
    series.volume = positive_key(file_text, "volume", path);
    series.kt = positive_key(file_text, "kt", path);
    series.dt = info.options.integrator.dt;
    const std::size_t beads = info.topology.bead_count();
    series.degrees_of_freedom = static_cast<double>(
        info.options.integrator.thermostat == md::Thermostat::kLangevin ? 3 * beads : 3 * beads - 3);
    const std::vector<io::Column> columns = io::parse_columns(io::field_value(file_text, "columns"));
    const auto column = [&](std::string_view name) {
        for (std::size_t c = 0; c < columns.size(); ++c) {
            if (columns[c].name == name) {
                return c;
            }
        }
        throw io::FormatError(std::format("{} has no column {}", path.string(), name));
    };
    const std::size_t step = column("step");
    const std::size_t time = column("time");
    const std::size_t dpd_steps = column("dpd_steps");
    const std::size_t pressure = column("pressure");
    std::array<std::size_t, 6> total{};
    std::array<std::size_t, 6> dpd{};
    for (std::size_t k = 0; k < 6; ++k) {
        total[k] = column(std::format("p_{}", stress::kComponents[k]));
        dpd[k] = column(std::format("dpd_{}", stress::kComponents[k]));
    }
    std::array<std::size_t, 3> kinetic{};
    for (std::size_t k = 0; k < 3; ++k) {
        kinetic[k] = column(std::format("kinetic_{}", stress::kComponents[k]));
    }
    while (const std::optional<io::Record> record = reader.next()) {
        if (record->kind != io::RecordKind::kEnergy) {
            continue;
        }
        const io::EnergyBlock block = io::decode_energy_block(record->payload);
        if (block.columns != columns.size()) {
            throw io::FormatError(std::format("{} has a block of {} columns, not {}", path.string(), block.columns,
                                              columns.size()));
        }
        for (std::size_t r = 0; r < block.rows; ++r) {
            const std::uint64_t* row = block.values.data() + r * block.columns;
            const auto value = [row](std::size_t c) { return std::bit_cast<double>(row[c]); };
            if (keep && !keep(row[step])) {
                continue;
            }
            series.kinetic_trace.push_back(value(kinetic[0]) + value(kinetic[1]) + value(kinetic[2]));
            series.steps.push_back(row[step]);
            series.times.push_back(value(time));
            series.dpd_steps.push_back(row[dpd_steps]);
            series.pressure.push_back(value(pressure));
            std::array<double, 6> p{};
            std::array<double, 6> without{};
            for (std::size_t k = 0; k < 6; ++k) {
                p[k] = value(total[k]);
                without[k] = p[k] - value(dpd[k]);
            }
            series.total.push_back(p);
            series.no_dpd.push_back(without);
        }
    }
    stop_reason = reader.stop_reason();
    return series;
}

std::vector<RelaxationRow> stress_relaxation(const StressSeries& series, std::size_t first, std::size_t last,
                                             std::size_t max_lag, bool centred) {
    if (last > series.rows() || first >= last) {
        throw std::invalid_argument("the stretch of stress rows is empty");
    }
    const std::size_t count = last - first;
    if (max_lag >= count) {
        throw std::invalid_argument(std::format("a lag of {} rows does not fit a stretch of {} rows", max_lag, count));
    }
    const std::uint64_t spacing = count > 1 ? series.steps[first + 1] - series.steps[first] : 0;
    for (std::size_t i = first + 1; i < last; ++i) {
        if (series.steps[i] - series.steps[i - 1] != spacing) {
            throw std::invalid_argument(std::format("stress rows at steps {} and {} break the even spacing of {} steps",
                                                    series.steps[i - 1], series.steps[i], spacing));
        }
    }
    std::vector<std::array<double, 6>> total(count);
    std::vector<std::array<double, 6>> no_dpd(count);
    for (std::size_t i = 0; i < count; ++i) {
        total[i] = traceless_components(series.total[first + i]);
        no_dpd[i] = traceless_components(series.no_dpd[first + i]);
    }
    if (centred) {
        for (std::vector<std::array<double, 6>>* values : {&total, &no_dpd}) {
            std::array<double, 6> mean{};
            for (const std::array<double, 6>& row : *values) {
                for (std::size_t c = 0; c < 6; ++c) {
                    mean[c] += row[c] / static_cast<double>(count);
                }
            }
            for (std::array<double, 6>& row : *values) {
                for (std::size_t c = 0; c < 6; ++c) {
                    row[c] -= mean[c];
                }
            }
        }
    }
    std::vector<std::size_t> lags;
    for (std::size_t lag = 0; lag <= max_lag;
         lag = lag < 128 ? lag + 1 : static_cast<std::size_t>(std::ceil(1.05 * static_cast<double>(lag)))) {
        lags.push_back(lag);
    }
    if (lags.back() != max_lag) {
        lags.push_back(max_lag);
    }
    const double scale = series.volume / series.kt;
    std::vector<RelaxationRow> rows;
    for (const std::size_t lag : lags) {
        const std::size_t origins = count - lag;
        double sum = 0.0;
        double sum_no_dpd = 0.0;
        for (std::size_t i = 0; i < origins; ++i) {
            for (std::size_t c = 0; c < 6; ++c) {
                sum += kWeights[c] * total[i][c] * total[i + lag][c];
                sum_no_dpd += kWeights[c] * no_dpd[i][c] * no_dpd[i + lag][c];
            }
        }
        RelaxationRow row;
        row.lag_rows = lag;
        row.lag_steps = lag * spacing;
        row.lag_time = static_cast<double>(row.lag_steps) * series.dt;
        row.origins = origins;
        row.g = scale * sum / static_cast<double>(origins);
        row.g_no_dpd = scale * sum_no_dpd / static_cast<double>(origins);
        if (!rows.empty()) {
            const RelaxationRow& before = rows.back();
            const double width = row.lag_time - before.lag_time;
            row.integral = before.integral + 0.5 * width * (before.g + row.g);
            row.integral_no_dpd = before.integral_no_dpd + 0.5 * width * (before.g_no_dpd + row.g_no_dpd);
        }
        rows.push_back(row);
    }
    return rows;
}

}  // namespace mnemo::analysis

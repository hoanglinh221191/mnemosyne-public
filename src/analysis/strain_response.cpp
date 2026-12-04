#include "analysis/strain_response.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "core/box.hpp"
#include "rng/pcg32.hpp"

namespace mnemo::analysis {
namespace {

constexpr std::uint32_t kNone = 0xFFFFFFFFU;

// The q-quantile of sorted values, interpolating between order statistics.
double quantile(const std::vector<double>& sorted, double q) {
    const double position = q * static_cast<double>(sorted.size() - 1);
    const auto below = static_cast<std::size_t>(std::floor(position));
    const std::size_t above = std::min(below + 1, sorted.size() - 1);
    const double weight = position - static_cast<double>(below);
    return sorted[below] + weight * (sorted[above] - sorted[below]);
}

}  // namespace

StrainBins::StrainBins(double spacing) : spacing_(spacing) {
    if (!(spacing > 0.0) || !std::isfinite(spacing)) {
        throw std::invalid_argument("the stress rows of a step strain need a positive spacing");
    }
    single_rows_ = static_cast<std::size_t>(std::ceil(kFirstBin / spacing - 1e-9));
}

std::size_t StrainBins::index(double lag) const noexcept {
    if (!(lag >= -1e-9 * spacing_)) {
        return npos;
    }
    if (lag < kFirstBin * (1.0 - 1e-9)) {
        return static_cast<std::size_t>(std::llround(std::max(lag, 0.0) / spacing_));
    }
    const double octave = std::floor(std::log2(lag / kFirstBin) + 1e-9);
    return single_rows_ + static_cast<std::size_t>(std::max(octave, 0.0));
}

double StrainBins::lo(std::size_t bin) const noexcept {
    if (bin < single_rows_) {
        return static_cast<double>(bin) * spacing_;
    }
    return kFirstBin * std::ldexp(1.0, static_cast<int>(bin - single_rows_));
}

double StrainBins::hi(std::size_t bin) const noexcept {
    if (bin < single_rows_) {
        return static_cast<double>(bin) * spacing_;
    }
    return kFirstBin * std::ldexp(1.0, static_cast<int>(bin - single_rows_) + 1);
}

AxisSeries axis_series(const StressSeries& series, int axis) {
    if (axis < 0 || axis > 2) {
        throw std::invalid_argument("the axis of a step strain must be 0, 1 or 2");
    }
    const auto a = static_cast<std::size_t>(axis);
    const std::size_t b = (a + 1) % 3;
    const std::size_t c = (a + 2) % 3;
    AxisSeries out;
    out.steps = series.steps;
    out.n.reserve(series.rows());
    out.n_dpd.reserve(series.rows());
    out.temperature.reserve(series.rows());
    for (std::size_t row = 0; row < series.rows(); ++row) {
        const std::array<double, 6>& p = series.no_dpd[row];
        const std::array<double, 6>& q = series.total[row];
        out.n.push_back(p[a] - 0.5 * (p[b] + p[c]));
        out.n_dpd.push_back(q[a] - 0.5 * (q[b] + q[c]));
        out.temperature.push_back(series.temperature(row));
    }
    return out;
}

std::vector<PairBinValue> pair_response(const StrainBins& bins, const AxisSeries& plus, const AxisSeries& minus,
                                        const AxisSeries* zero, std::uint64_t start_step, double dt, double hencky) {
    if (!(hencky > 0.0)) {
        throw std::invalid_argument("the +E branch of a pair needs E > 0");
    }
    struct Sums {
        std::size_t rows = 0;
        std::size_t even_rows = 0;
        double lag = 0.0;
        double plus = 0.0;
        double minus = 0.0;
        double plus_dpd = 0.0;
        double minus_dpd = 0.0;
        double even_plus = 0.0;
        double even_minus = 0.0;
        double even_zero = 0.0;
    };
    std::vector<Sums> sums;
    std::size_t j = 0;
    std::size_t k = 0;
    for (std::size_t i = 0; i < plus.steps.size(); ++i) {
        const std::uint64_t step = plus.steps[i];
        if (step < start_step) {
            continue;
        }
        while (j < minus.steps.size() && minus.steps[j] < step) {
            ++j;
        }
        if (j == minus.steps.size() || minus.steps[j] != step) {
            continue;
        }
        const double lag = static_cast<double>(step - start_step) * dt;
        const std::size_t bin = bins.index(lag);
        if (bin == StrainBins::npos) {
            continue;
        }
        if (bin >= sums.size()) {
            sums.resize(bin + 1);
        }
        Sums& s = sums[bin];
        ++s.rows;
        s.lag += lag;
        s.plus += plus.n[i];
        s.minus += minus.n[j];
        s.plus_dpd += plus.n_dpd[i];
        s.minus_dpd += minus.n_dpd[j];
        if (zero != nullptr) {
            while (k < zero->steps.size() && zero->steps[k] < step) {
                ++k;
            }
            if (k < zero->steps.size() && zero->steps[k] == step) {
                ++s.even_rows;
                s.even_plus += plus.n[i];
                s.even_minus += minus.n[j];
                s.even_zero += zero->n[k];
            }
        }
    }
    std::vector<PairBinValue> values(sums.size());
    for (std::size_t bin = 0; bin < sums.size(); ++bin) {
        const Sums& s = sums[bin];
        PairBinValue& v = values[bin];
        v.rows = s.rows;
        v.even_rows = s.even_rows;
        if (s.rows > 0) {
            const auto count = static_cast<double>(s.rows);
            v.lag = s.lag / count;
            v.n_plus = s.plus / count;
            v.n_minus = s.minus / count;
            v.g = -(v.n_plus - v.n_minus) / (6.0 * hencky);
            v.g_dpd = -((s.plus_dpd - s.minus_dpd) / count) / (6.0 * hencky);
        }
        if (s.even_rows > 0) {
            const auto count = static_cast<double>(s.even_rows);
            v.n_zero = s.even_zero / count;
            v.g_even = -(0.5 * (s.even_plus + s.even_minus) / count - v.n_zero) / (3.0 * hencky);
        }
    }
    return values;
}

std::vector<BinEstimate> bootstrap_bins(const std::vector<std::vector<double>>& values,
                                        const std::vector<std::size_t>& labels, std::size_t resamples,
                                        std::uint64_t seed) {
    if (values.size() != labels.size()) {
        throw std::invalid_argument("bootstrap_bins needs one label per pair");
    }
    std::size_t bins = 0;
    std::size_t label_count = 0;
    for (std::size_t p = 0; p < values.size(); ++p) {
        bins = std::max(bins, values[p].size());
        label_count = std::max(label_count, labels[p] + 1);
    }
    std::vector<double> sum(label_count * bins, 0.0);
    std::vector<std::size_t> count(label_count * bins, 0);
    for (std::size_t p = 0; p < values.size(); ++p) {
        for (std::size_t b = 0; b < values[p].size(); ++b) {
            if (std::isfinite(values[p][b])) {
                sum[labels[p] * bins + b] += values[p][b];
                ++count[labels[p] * bins + b];
            }
        }
    }
    std::vector<BinEstimate> out(bins);
    for (std::size_t b = 0; b < bins; ++b) {
        double total = 0.0;
        for (std::size_t l = 0; l < label_count; ++l) {
            out[b].pairs += count[l * bins + b];
            out[b].replicas += count[l * bins + b] > 0 ? 1 : 0;
            total += sum[l * bins + b];
        }
        if (out[b].pairs > 0) {
            out[b].mean = total / static_cast<double>(out[b].pairs);
        }
    }
    if (resamples == 0 || label_count == 0) {
        return out;
    }
    rng::Pcg32 random(seed, 1);
    std::vector<std::vector<double>> draws(bins);
    std::vector<std::size_t> pick(label_count);
    for (std::size_t r = 0; r < resamples; ++r) {
        for (std::size_t& label : pick) {
            label = std::min(label_count - 1,
                             static_cast<std::size_t>(random.next_unit() * static_cast<double>(label_count)));
        }
        for (std::size_t b = 0; b < bins; ++b) {
            double s = 0.0;
            std::size_t c = 0;
            for (const std::size_t label : pick) {
                s += sum[label * bins + b];
                c += count[label * bins + b];
            }
            if (c > 0) {
                draws[b].push_back(s / static_cast<double>(c));
            }
        }
    }
    for (std::size_t b = 0; b < bins; ++b) {
        std::vector<double>& d = draws[b];
        if (d.size() < 2) {
            continue;
        }
        std::sort(d.begin(), d.end());
        out[b].low = quantile(d, 0.025);
        out[b].high = quantile(d, 0.975);
        double total = 0.0;
        for (const double value : d) {
            total += value;
        }
        const double mean = total / static_cast<double>(d.size());
        double variance = 0.0;
        for (const double value : d) {
            variance += (value - mean) * (value - mean) / static_cast<double>(d.size() - 1);
        }
        out[b].se = std::sqrt(variance);
    }
    return out;
}

std::array<int, 3> ring_winding(const model::Topology& topology, const io::Frame& frame,
                                const OComponent& component) {
    if (!component.ring() || !frame.has_graph) {
        return {};
    }
    std::vector<std::array<std::uint32_t, 2>> partners(topology.motif_count(), {kNone, kNone});
    for (const std::array<std::uint32_t, 2>& edge : frame.graph.edges) {
        const std::uint32_t a = edge[0];
        const std::uint32_t b = edge[1];
        if (frame.graph.z[a] == 0 || frame.graph.z[b] == 0) {
            continue;
        }
        (partners[a][0] == kNone ? partners[a][0] : partners[a][1]) = b;
        (partners[b][0] == kNone ? partners[b][0] : partners[b][1]) = a;
    }
    const std::uint32_t first = component.members.front();
    std::uint32_t previous = kNone;
    std::uint32_t current = first;
    std::array<double, 3> sum{};
    for (std::size_t k = 0; k < component.members.size(); ++k) {
        const std::array<std::uint32_t, 2>& p = partners[current];
        const std::uint32_t next = p[0] != previous ? p[0] : p[1];
        if (next == kNone) {
            return {};
        }
        const std::size_t i = topology.motif_sticker[current];
        const std::size_t j = topology.motif_sticker[next];
        for (std::size_t plane = 0; plane < 3; ++plane) {
            const double length = frame.box[plane];
            sum[plane] += core::minimum_image(frame.position(plane, j) - frame.position(plane, i), length, 1.0 / length);
        }
        previous = current;
        current = next;
    }
    if (current != first) {
        return {};
    }
    std::array<int, 3> winding{};
    for (std::size_t plane = 0; plane < 3; ++plane) {
        winding[plane] = static_cast<int>(std::lround(sum[plane] / frame.box[plane]));
    }
    return winding;
}

}  // namespace mnemo::analysis

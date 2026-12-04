// -strain-response FILE: the step-strain response G(t_w + t, t_w) of pairs of branches +E and -E (docs/analysis.md,
// "Step strain"). FILE lists one pair per line, `plus minus zero label group`, with # comments and paths relative to
// FILE:
//   plus, minus  branches -from one checkpoint with -strain-hencky E > 0 and -E along one -strain-axis, the same seed
//   zero         the run they branched from, which went on without strain: its stress rows give N0 and the even
//                part, its frames the comparison of s and of the largest O-O component; - when there is none
//   label        the replica; the bootstrap resamples labels, since the pairs of one replica are not independent
//   group        what the pair is pooled with: pairs of one group and |E| make one curve, and a group a/b counts in
//                a as well
// Tables in -out:
//   strain_response.csv  per group, |E| and bin: pairs, replicas, G without the DPD part (the estimate), its bootstrap
//                        interval and se, G with the DPD part, the even part
//   strain_pairs.csv     per pair and bin; a pair left out (a branch that has no stress.mnm, as when the strain was
//                        refused) gets one line saying why
//   strain_heat.csv      per pair, the kinetic temperatures of the rows of the first 5 tau0
//   strain_checks.csv    per pair: s and the largest O-O component over the last 50 frames against the run without
//                        strain, the largest component at the strain and the O-O rings that wind round the box, and the
//                        peak of T+ - T0 and T- - T0 in the first 5 tau0
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include "analysis/components.hpp"
#include "analysis/run_reader.hpp"
#include "analysis/strain_response.hpp"
#include "analysis/stress_acf.hpp"
#include "app/analyze_order.hpp"
#include "app/commands.hpp"
#include "core/output.hpp"
#include "exec/executor.hpp"
#include "io/record.hpp"

namespace mnemo::app {
namespace {

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr std::size_t kResamples = 2000;    // bootstrap resamples of the replica labels
constexpr std::uint64_t kSeed = 20261112;   // of the bootstrap; each curve adds its index
constexpr std::size_t kCheckFrames = 50;    // the last frames of a branch whose s and largest component are compared
constexpr double kHeatWindow = 5.0;         // tau0 of the kinetic temperatures written to strain_heat.csv

std::string number(double value) { return std::isnan(value) ? std::string("nan") : std::format("{:.10g}", value); }

std::ofstream open_table(const std::filesystem::path& path, std::string_view header) {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error(std::format("cannot write {}", path.string()));
    }
    out << header << '\n';
    return out;
}

struct PairLine {
    std::filesystem::path plus;
    std::filesystem::path minus;
    std::optional<std::filesystem::path> zero;
    std::string label;
    std::string group;
    std::size_t line = 0;
};

std::vector<PairLine> read_pair_lines(const std::filesystem::path& source) {
    std::ifstream in(source);
    if (!in) {
        throw std::runtime_error(std::format("cannot read {}", source.string()));
    }
    const auto resolve = [&source](const std::string& text) {
        const std::filesystem::path path{text};
        return path.is_absolute() ? path : source.parent_path() / path;
    };
    std::vector<PairLine> pairs;
    std::size_t number_of_line = 0;
    for (std::string line; std::getline(in, line);) {
        ++number_of_line;
        if (const std::size_t hash = line.find('#'); hash != std::string::npos) {
            line.resize(hash);
        }
        std::vector<std::string> fields;
        std::size_t pos = 0;
        constexpr std::string_view kWhitespace = " \t\r\n\v\f";
        while ((pos = line.find_first_not_of(kWhitespace, pos)) != std::string::npos) {
            const std::size_t end = line.find_first_of(kWhitespace, pos);
            fields.push_back(line.substr(pos, end == std::string::npos ? std::string::npos : end - pos));
            pos = end;
        }
        if (fields.empty()) {
            continue;
        }
        if (fields.size() != 5) {
            throw std::runtime_error(std::format("{}:{}: a pair is 'plus minus zero label group' (zero - when there is "
                                                 "none), not {} fields",
                                                 source.string(), number_of_line, fields.size()));
        }
        PairLine pair;
        pair.plus = resolve(fields[0]);
        pair.minus = resolve(fields[1]);
        if (fields[2] != "-") {
            pair.zero = resolve(fields[2]);
        }
        pair.label = fields[3];
        pair.group = fields[4];
        pair.line = number_of_line;
        pairs.push_back(std::move(pair));
    }
    if (pairs.empty()) {
        throw std::runtime_error(std::format("{} lists no pair", source.string()));
    }
    std::set<std::filesystem::path> seen;
    for (const PairLine& pair : pairs) {
        for (const std::filesystem::path& branch : {pair.plus, pair.minus}) {
            if (!seen.insert(std::filesystem::weakly_canonical(branch)).second) {
                throw std::runtime_error(std::format("{}:{}: {} is listed twice", source.string(), pair.line,
                                                     branch.string()));
            }
        }
    }
    return pairs;
}

struct FrameStat {
    std::uint64_t step = 0;
    double s = 0.0;
    std::size_t largest = 0;
};

FrameStat frame_stat(const model::Topology& topology, const io::Frame& frame) {
    const analysis::OComponents components(topology, frame, 0, frame.step);
    FrameStat stat;
    stat.step = frame.step;
    stat.s = topology.motif_count() > 0
                 ? static_cast<double>(components.o_motifs()) / static_cast<double>(topology.motif_count())
                 : 0.0;
    stat.largest = components.components().empty() ? 0 : components.components().front().size();
    return stat;
}

analysis::RunInfo stress_info(const std::filesystem::path& dir) {
    const std::filesystem::path path = dir / "stress.mnm";
    io::RecordReader reader(path);
    return analysis::read_run_info(reader, path, "stress");
}

struct Branch {
    analysis::RunInfo info;
    analysis::StressSeries stress;
    analysis::AxisSeries axis;
    std::vector<FrameStat> frames;
    std::optional<io::Frame> first_frame;  // the frame at the strain
};

Branch read_branch(const std::filesystem::path& dir) {
    Branch branch;
    branch.info = stress_info(dir);
    if (!branch.info.options.strain.active()) {
        throw std::runtime_error(std::format("{} has no step strain (-strain-hencky) in its arg.in", dir.string()));
    }
    std::string stop;
    branch.stress = analysis::read_stress_series(dir / "stress.mnm", stop);
    branch.axis = analysis::axis_series(branch.stress, branch.info.options.strain.axis);
    if (std::filesystem::exists(dir / "traj.mnm")) {
        analysis::FrameStream frames(dir / "traj.mnm");
        while (const std::optional<io::Frame> frame = frames.next()) {
            if (!branch.first_frame) {
                branch.first_frame = *frame;
            }
            branch.frames.push_back(frame_stat(frames.info().topology, *frame));
        }
    }
    return branch;
}

struct HeatRow {
    std::uint64_t step = 0;
    double lag = 0.0;
    double plus = kNan;
    double minus = kNan;
    double zero = kNan;
};

struct Checks {
    std::size_t frames = 0;
    double s_plus = kNan;
    double s_minus = kNan;
    double s_zero = kNan;
    double largest_plus = kNan;
    double largest_minus = kNan;
    double largest_zero = kNan;
    std::size_t largest_at_strain = 0;
    bool largest_ring = false;
    std::string wrap_axes;      // of the O-O rings that wind round the box at the strain
    std::size_t wrapped = 0;    // motifs in those rings
    bool largest_wraps = false;
    double peak_plus = kNan;    // the largest T+ - T0 of the first 5 tau0 (T+ - kT without the run without strain)
    double peak_lag_plus = kNan;
    double peak_minus = kNan;
    double peak_lag_minus = kNan;
};

struct PairResult {
    PairLine line;
    std::string status = "ok";
    int axis = 0;
    double hencky = 0.0;
    double spacing = 0.0;  // tau0 between stress rows
    std::uint64_t start_step = 0;
    double start_time = 0.0;
    double age = kNan;  // since the start of the run without strain
    std::vector<analysis::PairBinValue> bins;
    std::vector<HeatRow> heat;
    Checks checks;
};

// One of the run's rows by step, or nullopt.
std::optional<std::size_t> row_of(const std::vector<std::uint64_t>& steps, std::uint64_t step) {
    const auto found = std::lower_bound(steps.begin(), steps.end(), step);
    if (found == steps.end() || *found != step) {
        return std::nullopt;
    }
    return static_cast<std::size_t>(found - steps.begin());
}

Checks pair_checks(const model::Topology& topology, const Branch& plus, const Branch& minus,
                   const std::map<std::uint64_t, FrameStat>* zero_frames, std::uint64_t start_step) {
    Checks checks;
    // The last frames of the +E branch after the strain, where -E (and the run without strain) has them too.
    std::map<std::uint64_t, const FrameStat*> minus_frames;
    for (const FrameStat& frame : minus.frames) {
        minus_frames.emplace(frame.step, &frame);
    }
    std::vector<const FrameStat*> chosen;
    for (auto frame = plus.frames.rbegin(); frame != plus.frames.rend() && chosen.size() < kCheckFrames; ++frame) {
        if (frame->step <= start_step || !minus_frames.contains(frame->step) ||
            (zero_frames != nullptr && !zero_frames->contains(frame->step))) {
            continue;
        }
        chosen.push_back(&*frame);
    }
    checks.frames = chosen.size();
    if (!chosen.empty()) {
        double s[3] = {0.0, 0.0, 0.0};
        double largest[3] = {0.0, 0.0, 0.0};
        for (const FrameStat* frame : chosen) {
            const FrameStat& other = *minus_frames.at(frame->step);
            s[0] += frame->s;
            s[1] += other.s;
            largest[0] += static_cast<double>(frame->largest);
            largest[1] += static_cast<double>(other.largest);
            if (zero_frames != nullptr) {
                const FrameStat& zero = zero_frames->at(frame->step);
                s[2] += zero.s;
                largest[2] += static_cast<double>(zero.largest);
            }
        }
        const auto n = static_cast<double>(chosen.size());
        checks.s_plus = s[0] / n;
        checks.s_minus = s[1] / n;
        checks.largest_plus = largest[0] / n;
        checks.largest_minus = largest[1] / n;
        if (zero_frames != nullptr) {
            checks.s_zero = s[2] / n;
            checks.largest_zero = largest[2] / n;
        }
    }
    // At the strain: the largest component and the rings that wind round the box (the strain keeps their winding).
    if (plus.first_frame && plus.first_frame->step == start_step) {
        const analysis::OComponents components(topology, *plus.first_frame, 0, start_step);
        if (!components.components().empty()) {
            checks.largest_at_strain = components.components().front().size();
            checks.largest_ring = components.components().front().ring();
        }
        std::array<bool, 3> axes{};
        for (std::size_t c = 0; c < components.components().size(); ++c) {
            const analysis::OComponent& component = components.components()[c];
            const std::array<int, 3> winding = analysis::ring_winding(topology, *plus.first_frame, component);
            if (winding[0] != 0 || winding[1] != 0 || winding[2] != 0) {
                checks.wrapped += component.size();
                checks.largest_wraps = checks.largest_wraps || c == 0;
                for (std::size_t k = 0; k < 3; ++k) {
                    axes[k] = axes[k] || winding[k] != 0;
                }
            }
        }
        for (std::size_t k = 0; k < 3; ++k) {
            if (axes[k]) {
                checks.wrap_axes += "xyz"[k];
            }
        }
    }
    return checks;
}

// The pairs that share one run without strain (or a pair without one), read together so that its long stress and
// frame streams are read once.
std::vector<PairResult> process_group(const std::vector<PairLine>& lines) {
    std::vector<PairResult> results(lines.size());
    std::vector<std::optional<Branch>> plus(lines.size());
    std::vector<std::optional<Branch>> minus(lines.size());
    for (std::size_t p = 0; p < lines.size(); ++p) {
        PairResult& result = results[p];
        result.line = lines[p];
        for (const std::filesystem::path& dir : {lines[p].plus, lines[p].minus}) {
            if (!std::filesystem::exists(dir / "stress.mnm")) {
                result.status = std::format("left out: {} has no stress.mnm (a refused or missing branch)", dir.string());
            }
        }
        if (result.status != "ok") {
            continue;
        }
        plus[p] = read_branch(lines[p].plus);
        minus[p] = read_branch(lines[p].minus);
        const md::StepStrain& up = plus[p]->info.options.strain;
        const md::StepStrain& down = minus[p]->info.options.strain;
        if (!(up.hencky > 0.0) || down.hencky != -up.hencky || down.axis != up.axis) {
            throw std::runtime_error(std::format(
                "line {}: the branches must have -strain-hencky E > 0 and -E along one axis; they have {} along {} "
                "and {} along {}",
                lines[p].line, up.hencky, "xyz"[up.axis], down.hencky, "xyz"[down.axis]));
        }
        if (plus[p]->info.run_start_step != minus[p]->info.run_start_step) {
            throw std::runtime_error(std::format("line {}: the branches start at steps {} and {}, not from one "
                                                 "checkpoint",
                                                 lines[p].line, plus[p]->info.run_start_step,
                                                 minus[p]->info.run_start_step));
        }
        result.axis = up.axis;
        result.hencky = up.hencky;
        result.start_step = plus[p]->info.run_start_step;
        result.start_time = plus[p]->info.run_start_time;
        result.spacing = static_cast<double>(plus[p]->info.options.stress_every) * plus[p]->info.options.integrator.dt;
    }

    // The run without strain: its rows and frames within the branches' spans.
    std::optional<analysis::StressSeries> zero_stress;
    std::map<std::uint64_t, FrameStat> zero_frames;
    std::optional<analysis::RunInfo> zero_info;
    if (lines.front().zero) {
        const std::filesystem::path& dir = *lines.front().zero;
        std::vector<std::pair<std::uint64_t, std::uint64_t>> spans;
        std::set<std::uint64_t> frame_steps;
        for (std::size_t p = 0; p < lines.size(); ++p) {
            if (plus[p] && !plus[p]->stress.steps.empty()) {
                spans.emplace_back(results[p].start_step, plus[p]->stress.steps.back());
                for (const FrameStat& frame : plus[p]->frames) {
                    frame_steps.insert(frame.step);
                }
            }
        }
        if (!spans.empty()) {
            zero_info = stress_info(dir);
            std::string stop;
            zero_stress = analysis::read_stress_series(dir / "stress.mnm", stop, [&spans](std::uint64_t step) {
                return std::any_of(spans.begin(), spans.end(),
                                   [step](const auto& span) { return step >= span.first && step <= span.second; });
            });
            if (std::filesystem::exists(dir / "traj.mnm")) {  // a run without frames gives no order checks
                analysis::FrameStream frames(dir / "traj.mnm");
                while (const std::optional<io::Frame> frame = frames.next()) {
                    if (frame_steps.contains(frame->step)) {
                        zero_frames.emplace(frame->step, frame_stat(frames.info().topology, *frame));
                    }
                }
            }
        }
    }

    for (std::size_t p = 0; p < lines.size(); ++p) {
        PairResult& result = results[p];
        if (result.status != "ok") {
            continue;
        }
        const Branch& up = *plus[p];
        const Branch& down = *minus[p];
        const double dt = up.info.options.integrator.dt;
        std::optional<analysis::AxisSeries> zero;
        if (zero_stress) {
            zero = analysis::axis_series(*zero_stress, result.axis);
            result.age = result.start_time - zero_info->run_start_time;
        }
        const analysis::StrainBins bins(result.spacing);
        result.bins = analysis::pair_response(bins, up.axis, down.axis, zero ? &*zero : nullptr, result.start_step, dt,
                                              result.hencky);
        // Kinetic temperatures of the first rows, and their peaks against the run without strain (or kT).
        const double kt = up.stress.kt;
        for (std::size_t i = 0; i < up.axis.steps.size(); ++i) {
            const std::uint64_t step = up.axis.steps[i];
            if (step < result.start_step) {
                continue;
            }
            const double lag = static_cast<double>(step - result.start_step) * dt;
            if (lag > kHeatWindow * (1.0 + 1e-9)) {
                break;
            }
            HeatRow row;
            row.step = step;
            row.lag = lag;
            row.plus = up.axis.temperature[i];
            if (const std::optional<std::size_t> j = row_of(down.axis.steps, step)) {
                row.minus = down.axis.temperature[*j];
            }
            if (zero) {
                if (const std::optional<std::size_t> k = row_of(zero->steps, step)) {
                    row.zero = zero->temperature[*k];
                }
            }
            const double reference = zero ? row.zero : kt;
            for (const auto& [value, peak, peak_lag] :
                 {std::tuple<double, double*, double*>{row.plus, &result.checks.peak_plus, &result.checks.peak_lag_plus},
                  std::tuple<double, double*, double*>{row.minus, &result.checks.peak_minus,
                                                       &result.checks.peak_lag_minus}}) {
                const double excess = value - reference;
                if (std::isfinite(excess) && !(excess <= *peak)) {
                    *peak = excess;
                    *peak_lag = lag;
                }
            }
            result.heat.push_back(row);
        }
        const Checks heat = result.checks;
        result.checks = pair_checks(up.info.topology, up, down, zero_stress ? &zero_frames : nullptr, result.start_step);
        result.checks.peak_plus = heat.peak_plus;
        result.checks.peak_lag_plus = heat.peak_lag_plus;
        result.checks.peak_minus = heat.peak_minus;
        result.checks.peak_lag_minus = heat.peak_lag_minus;
    }
    return results;
}

// The groups a pair counts in: its own and each prefix before a '/'.
std::vector<std::string> pooled_groups(const std::string& group) {
    std::vector<std::string> groups;
    for (std::size_t slash = group.find('/'); slash != std::string::npos; slash = group.find('/', slash + 1)) {
        groups.push_back(group.substr(0, slash));
    }
    groups.push_back(group);
    return groups;
}

}  // namespace

int run_strain_response(const cli::Options& options) {
    const std::filesystem::path source(options.strain_pairs);
    const std::vector<PairLine> lines = read_pair_lines(source);
    const std::filesystem::path out(options.out_dir);
    std::filesystem::create_directories(out);

    // Pairs grouped by their run without strain; a pair without one is a group of its own.
    std::map<std::filesystem::path, std::vector<PairLine>> by_zero;
    std::vector<std::vector<PairLine>> groups;
    for (const PairLine& line : lines) {
        if (line.zero) {
            by_zero[std::filesystem::weakly_canonical(*line.zero)].push_back(line);
        } else {
            groups.push_back({line});
        }
    }
    for (auto& [zero, members] : by_zero) {
        groups.push_back(std::move(members));
    }
    std::vector<std::vector<PairResult>> grouped(groups.size());
    exec::Executor executor(std::max<std::size_t>(1, std::min(options.threads, groups.size())));
    executor.for_each_dynamic(groups.size(), [&](std::size_t g, std::size_t) {
        try {
            grouped[g] = process_group(groups[g]);
        } catch (const std::exception& error) {
            throw std::runtime_error(std::format("{} (pairs from line {}): {}", source.string(), groups[g].front().line,
                                                 error.what()));
        }
    });
    std::vector<PairResult> results;
    for (std::vector<PairResult>& group : grouped) {
        for (PairResult& result : group) {
            results.push_back(std::move(result));
        }
    }
    std::sort(results.begin(), results.end(),
              [](const PairResult& a, const PairResult& b) { return a.line.line < b.line.line; });

    // The curves: one per pooled group and E.
    struct Curve {
        std::string group;
        double hencky = 0.0;
        std::vector<std::size_t> pairs;
    };
    std::vector<Curve> curves;
    for (std::size_t r = 0; r < results.size(); ++r) {
        if (results[r].status != "ok") {
            continue;
        }
        for (const std::string& group : pooled_groups(results[r].line.group)) {
            auto curve = std::find_if(curves.begin(), curves.end(), [&](const Curve& c) {
                return c.group == group && c.hencky == results[r].hencky;
            });
            if (curve == curves.end()) {
                curves.push_back({group, results[r].hencky, {}});
                curve = curves.end() - 1;
            }
            curve->pairs.push_back(r);
        }
    }
    std::sort(curves.begin(), curves.end(), [](const Curve& a, const Curve& b) {
        return a.group != b.group ? a.group < b.group : a.hencky < b.hencky;
    });

    std::ofstream response = open_table(out / "strain_response.csv",
                                        "group,hencky,bin,single_row,lag_lo,lag_hi,lag,pairs,replicas,g,g_low,g_high,"
                                        "g_se,g_dpd,g_dpd_low,g_dpd_high,even_pairs,g_even,g_even_low,g_even_high");
    std::vector<std::string> summary;
    for (std::size_t c = 0; c < curves.size(); ++c) {
        const Curve& curve = curves[c];
        const double spacing = results[curve.pairs.front()].spacing;
        for (const std::size_t r : curve.pairs) {
            if (std::abs(results[r].spacing - spacing) > 1e-12 * spacing) {
                throw std::runtime_error(std::format("group {}: stress rows {} and {} tau0 apart in one curve",
                                                     curve.group, spacing, results[r].spacing));
            }
        }
        const analysis::StrainBins bins(spacing);
        std::map<std::string, std::size_t> label_index;
        std::vector<std::size_t> labels;
        std::vector<std::vector<double>> g;
        std::vector<std::vector<double>> g_dpd;
        std::vector<std::vector<double>> g_even;
        std::vector<std::vector<double>> lag;
        for (const std::size_t r : curve.pairs) {
            labels.push_back(label_index.try_emplace(results[r].line.label, label_index.size()).first->second);
            g.emplace_back();
            g_dpd.emplace_back();
            g_even.emplace_back();
            lag.emplace_back();
            for (const analysis::PairBinValue& value : results[r].bins) {
                g.back().push_back(value.g);
                g_dpd.back().push_back(value.g_dpd);
                g_even.back().push_back(value.g_even);
                lag.back().push_back(value.lag);
            }
        }
        const std::uint64_t seed = kSeed + c;
        const std::vector<analysis::BinEstimate> main = analysis::bootstrap_bins(g, labels, kResamples, seed);
        const std::vector<analysis::BinEstimate> dpd = analysis::bootstrap_bins(g_dpd, labels, kResamples, seed);
        const std::vector<analysis::BinEstimate> even = analysis::bootstrap_bins(g_even, labels, kResamples, seed);
        const std::vector<analysis::BinEstimate> lags = analysis::bootstrap_bins(lag, labels, 0, seed);
        for (std::size_t b = 0; b < main.size(); ++b) {
            if (main[b].pairs == 0) {
                continue;
            }
            const analysis::BinEstimate none;
            const analysis::BinEstimate& d = b < dpd.size() ? dpd[b] : none;
            const analysis::BinEstimate& e = b < even.size() ? even[b] : none;
            response << std::format("{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}\n",
                                    csv_field(curve.group), number(curve.hencky), b, bins.single_row(b) ? 1 : 0,
                                    number(bins.lo(b)), number(bins.hi(b)), number(lags[b].mean), main[b].pairs,
                                    main[b].replicas, number(main[b].mean), number(main[b].low), number(main[b].high),
                                    number(main[b].se), number(d.mean), number(d.low), number(d.high), e.pairs,
                                    number(e.mean), number(e.low), number(e.high));
        }
        std::string line = std::format("  {} E {}: {} pairs of {} replicas;", curve.group, curve.hencky,
                                       curve.pairs.size(), label_index.size());
        for (const double at : {0.0, 0.75, 1.5, 12.0, 96.0, 768.0}) {
            const std::size_t b = bins.index(at);
            if (b < main.size() && main[b].pairs > 0) {
                line += std::format(" G({}) {:.4g} [{:.4g}, {:.4g}]",
                                    bins.single_row(b) ? std::format("{:g}", bins.lo(b))
                                                       : std::format("{:g}-{:g}", bins.lo(b), bins.hi(b)),
                                    main[b].mean, main[b].low, main[b].high);
            }
        }
        summary.push_back(line);
    }

    std::ofstream pairs = open_table(out / "strain_pairs.csv",
                                     "line,label,group,plus,minus,zero,axis,hencky,start_step,start_time,age,status,bin,"
                                     "single_row,lag_lo,lag_hi,rows,even_rows,lag,n_plus,n_minus,n_zero,g,g_dpd,g_even");
    std::ofstream heat = open_table(out / "strain_heat.csv", "line,label,group,axis,hencky,step,lag,t_plus,t_minus,t_zero");
    std::ofstream checks = open_table(
        out / "strain_checks.csv",
        "line,label,group,axis,hencky,age,frames,s_plus,s_minus,s_zero,largest_plus,largest_minus,largest_zero,"
        "largest_at_strain,largest_ring,largest_wraps,wrap_axes,wrapped_motifs,dt_peak_plus,lag_peak_plus,"
        "dt_peak_minus,lag_peak_minus");
    std::size_t left_out = 0;
    for (const PairResult& result : results) {
        const PairLine& line = result.line;
        const std::string head = std::format(
            "{},{},{},{},{},{}", line.line, csv_field(line.label), csv_field(line.group), csv_field(line.plus.string()),
            csv_field(line.minus.string()), line.zero ? csv_field(line.zero->string()) : std::string("-"));
        if (result.status != "ok") {
            ++left_out;
            // axis ... age empty, the status, and the 13 columns of a bin empty
            pairs << std::format("{}{}{}{}\n", head, std::string(6, ','), csv_field(result.status), std::string(13, ','));
            continue;
        }
        const analysis::StrainBins bins(result.spacing);
        for (std::size_t b = 0; b < result.bins.size(); ++b) {
            const analysis::PairBinValue& v = result.bins[b];
            if (v.rows == 0) {
                continue;
            }
            pairs << std::format("{},{},{},{},{},{},ok,{},{},{},{},{},{},{},{},{},{},{},{},{}\n", head,
                                 "xyz"[result.axis], number(result.hencky), result.start_step,
                                 number(result.start_time), number(result.age), b, bins.single_row(b) ? 1 : 0,
                                 number(bins.lo(b)), number(bins.hi(b)), v.rows, v.even_rows, number(v.lag),
                                 number(v.n_plus), number(v.n_minus), number(v.n_zero), number(v.g), number(v.g_dpd),
                                 number(v.g_even));
        }
        const std::string short_head =
            std::format("{},{},{},{},{}", line.line, csv_field(line.label), csv_field(line.group), "xyz"[result.axis],
                        number(result.hencky));
        for (const HeatRow& row : result.heat) {
            heat << std::format("{},{},{},{},{},{}\n", short_head, row.step, number(row.lag), number(row.plus),
                                number(row.minus), number(row.zero));
        }
        const Checks& c = result.checks;
        checks << std::format("{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}\n", short_head, number(result.age),
                              c.frames, number(c.s_plus), number(c.s_minus), number(c.s_zero), number(c.largest_plus),
                              number(c.largest_minus), number(c.largest_zero), c.largest_at_strain,
                              c.largest_ring ? 1 : 0, c.largest_wraps ? 1 : 0, c.wrap_axes, c.wrapped,
                              number(c.peak_plus), number(c.peak_lag_plus), number(c.peak_minus),
                              number(c.peak_lag_minus));
    }

    if (!options.quiet) {
        print_line("step-strain response: {} pairs ({} left out) from {}; {} curves; tables in {}", results.size(),
                   left_out, source.string(), curves.size(), out.string());
        for (const std::string& line : summary) {
            print_line("{}", line);
        }
    }
    return 0;
}

}  // namespace mnemo::app

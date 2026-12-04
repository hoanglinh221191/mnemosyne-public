#include "validate/check_step.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <optional>
#include <stdexcept>
#include <string>

#include "analysis/bonds.hpp"
#include "analysis/msd.hpp"
#include "analysis/run_reader.hpp"
#include "analysis/stress_acf.hpp"
#include "io/checkpoint.hpp"
#include "md/params.hpp"
#include "validate/run_observables.hpp"
#include "validate/statistics.hpp"

namespace mnemo::validate {
namespace {

constexpr double kMargin = 0.05;
constexpr double kRowInterval = 0.5;      // tau0 between energy rows
constexpr double kFrameInterval = 1.0;    // tau0 between frames
constexpr double kStressInterval = 0.05;  // tau0 between stress rows, the same times in both branches
constexpr double kStressLag = 1.0;        // tau0: G(t) is integrated up to here

std::filesystem::path replica_root(const std::filesystem::path& out, std::size_t replica) {
    return out / "runs" / "dt" / std::format("r{}", replica);
}

std::string branch_name(double dt) { return std::format("dt{}", dt); }

cli::Options melt_options(const StepTest& test, const std::filesystem::path& root, std::uint64_t seed) {
    cli::Options o = test.melt;
    o.seed = seed;
    o.out_dir = (root / "melt").string();
    return o;
}

cli::Options branch_options(const StepTest& test, const std::filesystem::path& root, std::uint64_t seed, double dt) {
    cli::Options o = test.branch;
    o.seed = seed;
    o.integrator.dt = dt;
    o.steps = static_cast<std::size_t>(std::llround(test.branch_time / dt));
    o.thermo_every = std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(kRowInterval / dt)));
    o.traj_every = std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(kFrameInterval / dt)));
    o.stress_every = std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(kStressInterval / dt)));
    o.checkpoint_every = 0;
    o.from = (root / "melt" / io::kCheckpointName).string();
    o.out_dir = (root / branch_name(dt)).string();
    return o;
}

struct Observables {
    std::vector<std::string> names;
    std::vector<double> values;

    void add(std::string name, double value) {
        names.push_back(std::move(name));
        values.push_back(value);
    }
};

// Area under the Kaplan-Meier survival up to `horizon` steps (the restricted mean lifetime, in steps).
double restricted_mean(const std::vector<analysis::BondAnalysis::SurvivalRow>& rows, double horizon) {
    double area = 0.0;
    double last_time = 0.0;
    double last_survival = 1.0;
    for (const analysis::BondAnalysis::SurvivalRow& row : rows) {
        const auto time = static_cast<double>(row.lifetime);
        if (time >= horizon) {
            break;
        }
        area += last_survival * (time - last_time);
        last_time = time;
        last_survival = row.survival;
    }
    return area + last_survival * (horizon - last_time);
}

Observables branch_observables(const std::filesystem::path& dir, const StepTest& test, double dt) {
    const EnergyTable energy = read_energy(dir / "energy.mnm");
    if (energy.rows.size() < 2) {
        throw std::runtime_error(std::format("{} has too few energy rows", dir.string()));
    }
    const cli::Options& o = test.branch;
    const auto beads = static_cast<double>(o.system.chains * o.system.beads_per_chain);
    const auto motifs = static_cast<double>(o.system.chains * o.system.motifs_per_chain);
    const std::size_t time = energy.column("time");
    const double start = energy.rows.front()[time];
    const double length = test.branch_time;
    Observables observables;

    const std::vector<std::pair<double, double>> windows{
        {0.0, 0.05 * length}, {0.05 * length, 0.25 * length}, {0.25 * length, length + 1e-9}};
    for (const auto& [from, to] : windows) {
        const std::string tag = std::format("[{:g}, {:g}] tau0", from, std::min(to, length));
        std::array<double, 6> sums{};
        std::size_t rows = 0;
        for (const std::vector<double>& row : energy.rows) {
            const double t = row[time] - start;
            if (t < from || t >= to) {
                continue;
            }
            sums[0] += row[energy.column("temperature")];
            sums[1] += row[energy.column("potential")] / beads;
            sums[2] += row[energy.column("sticker")] / beads;
            sums[3] += row[energy.column("edges")] / motifs;
            sums[4] += row[energy.column("oo_edges")] / motifs;
            sums[5] += row[energy.column("o_motifs")] / motifs;
            ++rows;
        }
        const auto mean = [&](std::size_t k) { return rows > 0 ? sums[k] / static_cast<double>(rows) : std::nan(""); };
        observables.add("T " + tag, mean(0));
        observables.add("potential per bead " + tag, mean(1));
        observables.add("sticker energy per bead " + tag, mean(2));
        observables.add("edges per motif " + tag, mean(3));
        observables.add("O-O edges per motif " + tag, mean(4));
        observables.add("s " + tag, mean(5));
    }

    // Stress: the mean pressure in each window, and over the last one G(0) and the integral of G to kStressLag
    // with and without the DPD part, from the deviations from the window's means: the branches age, and the melt
    // keeps some of the lattice start's alignment, whose square would otherwise dominate. A branch run before
    // stress output existed has no stress.mnm: nan.
    std::optional<analysis::StressSeries> stress;
    if (std::filesystem::exists(dir / "stress.mnm")) {
        std::string stop;
        stress = analysis::read_stress_series(dir / "stress.mnm", stop);
        if (!stop.empty() || stress->rows() < 2) {
            throw std::runtime_error(std::format("{}: stress.mnm ends early: {}", dir.string(), stop));
        }
    }
    const auto stress_rows_in = [&](double from, double to) {
        std::pair<std::size_t, std::size_t> range{0, 0};
        bool found = false;
        for (std::size_t i = 0; i < stress->rows(); ++i) {
            const double t = stress->times[i] - stress->times.front();
            if (t >= from && t < to) {
                range.first = found ? range.first : i;
                range.second = i + 1;
                found = true;
            }
        }
        return range;
    };
    for (const auto& [from, to] : windows) {
        double mean = std::nan("");
        if (stress) {
            const auto [begin, end] = stress_rows_in(from, to);
            if (end > begin) {
                mean = 0.0;
                for (std::size_t i = begin; i < end; ++i) {
                    mean += stress->pressure[i] / static_cast<double>(end - begin);
                }
            }
        }
        observables.add(std::format("pressure [{:g}, {:g}] tau0", from, std::min(to, length)), mean);
    }
    {
        const auto& [from, to] = windows.back();
        const std::string tag = std::format("[{:g}, {:g}] tau0", from, std::min(to, length));
        std::array<double, 3> values{std::nan(""), std::nan(""), std::nan("")};
        if (stress) {
            const auto [begin, end] = stress_rows_in(from, to);
            const double row_time = static_cast<double>(stress->steps[1] - stress->steps[0]) * stress->dt;
            const auto lag = static_cast<std::size_t>(std::llround(kStressLag / row_time));
            if (end > begin + lag) {
                const std::vector<analysis::RelaxationRow> relaxation =
                    analysis::stress_relaxation(*stress, begin, end, lag, true);
                values = {relaxation.front().g_no_dpd, relaxation.back().integral, relaxation.back().integral_no_dpd};
            }
        }
        observables.add("G(0) without DPD " + tag, values[0]);
        observables.add(std::format("integral of G to {:g} tau0 {}", kStressLag, tag), values[1]);
        observables.add(std::format("integral of G to {:g} tau0 without DPD {}", kStressLag, tag), values[2]);
    }

    const std::vector<double>& first = energy.rows.front();
    const std::vector<double>& last = energy.rows.back();
    const double duration = last[time] - first[time];
    for (const auto& [column, label] : {std::pair{"links", "links"}, std::pair{"unlinks", "unlinks"},
                                        std::pair{"to_o", "D->O switches"}, std::pair{"to_d", "O->D switches"}}) {
        const std::size_t c = energy.column(column);
        observables.add(std::format("{} per motif and tau0", label), (last[c] - first[c]) / (motifs * duration));
    }

    // Bond lifetimes from the event log.
    analysis::BondAnalysis bonds(static_cast<std::size_t>(motifs), {}, {});
    std::string stop_reason;
    (void)analysis::replay_events(
        dir / "events.mnm", [&](std::uint64_t step, const io::GraphSnapshot& graph) { bonds.graph(step, graph); },
        [&](const stickers::ReactionEvent& event) { bonds.event(event); }, stop_reason);
    if (!stop_reason.empty()) {
        throw std::runtime_error(std::format("{}: the event log ends early: {}", dir.string(), stop_reason));
    }
    bonds.finish(static_cast<std::uint64_t>(last[energy.column("step")]));
    const double horizon = 0.25 * length;
    observables.add(std::format("restricted mean bond lifetime to {:g} tau0", horizon),
                    dt * restricted_mean(bonds.survival(), horizon / dt));

    // MSD from the quench.
    analysis::FrameStream frames(dir / "traj.mnm");
    analysis::MsdFromOrigins msd(frames.info().topology, {0});
    std::size_t index = 0;
    while (const std::optional<io::Frame> frame = frames.next()) {
        msd.add(index++, *frame);
    }
    for (const double lag : {0.005 * length, 0.05 * length, 0.5 * length}) {
        const analysis::MsdFromOrigins::Row* best = nullptr;
        for (const analysis::MsdFromOrigins::Row& row : msd.rows()) {
            if (best == nullptr || std::abs(row.time - row.origin_time - lag) < std::abs(best->time - best->origin_time - lag)) {
                best = &row;
            }
        }
        observables.add(std::format("bead MSD at {:g} tau0", lag), best != nullptr ? best->msd.beads : std::nan(""));
        observables.add(std::format("chain MSD at {:g} tau0", lag), best != nullptr ? best->msd.chains : std::nan(""));
    }
    return observables;
}

}  // namespace

std::vector<Job> StepCheck::jobs(const std::filesystem::path& out, ValidationLog& log) const {
    std::vector<Job> jobs;
    const auto beads = static_cast<double>(test_.melt.system.chains * test_.melt.system.beads_per_chain);
    for (std::size_t r = 0; r < test_.replicas; ++r) {
        const std::filesystem::path root = replica_root(out, r);
        const std::uint64_t seed = test_.seed_base + test_.seed_offset + r;
        const cli::Options melt = melt_options(test_, root, seed);
        const cli::Options coarse = branch_options(test_, root, seed, test_.dt);
        const cli::Options fine = branch_options(test_, root, seed, 0.5 * test_.dt);
        const double cost = beads * static_cast<double>(melt.steps + coarse.steps + fine.steps);
        jobs.push_back({std::format("dt/r{}", r), cost, [melt, coarse, fine, &log] {
                            run_or_continue(melt, log);
                            run_or_continue(coarse, log);
                            run_or_continue(fine, log);
                        }});
    }
    return jobs;
}

CheckResult StepCheck::analyze(const std::filesystem::path& out, bool with_runs) const {
    CheckResult result;
    const cli::Options& model = test_.branch;
    result.markdown = std::format(
        "## Time step in the dense system\n\n"
        "{} replicas of the model of the command line ({} chains of {} beads at density {}, {} thermostat, "
        "attraction lambda = {}, kappa_d = {}, kappa_o = {}): a melt of {:g} tau0 without stickers from the lattice "
        "start, then the stickers on for {:g} tau0 at dt = {} and again at dt = {} from the same checkpoint and seed. "
        "Each observable's relative change (dt against dt / 2) is averaged over the pairs; pass when its 90 % "
        "interval (t, paired) lies within +-5 %, fail when it lies wholly outside, underpowered when it is wider "
        "than the margin, inconclusive otherwise. Stress rows come every {:g} tau0 in both branches; G(t) is the "
        "stress relaxation of docs/analysis.md over the last window, of the deviations from the window's means, here "
        "only a paired observable (the system ages after the quench).\n\n",
        test_.replicas, model.system.chains, model.system.beads_per_chain, model.system.density,
        md::thermostat_name(model.integrator.thermostat), model.force_field.attraction.lambda,
        model.force_field.bend.kappa_d, model.force_field.bend.kappa_o, test_.melt_time, test_.branch_time, test_.dt,
        0.5 * test_.dt, kStressInterval);
    if (!with_runs) {
        return result;
    }
    std::vector<std::string> names;
    std::vector<std::vector<double>> coarse;  // [observable][replica]
    std::vector<std::vector<double>> fine;
    for (std::size_t r = 0; r < test_.replicas; ++r) {
        const std::filesystem::path root = replica_root(out, r);
        const Observables a = branch_observables(root / branch_name(test_.dt), test_, test_.dt);
        const Observables b = branch_observables(root / branch_name(0.5 * test_.dt), test_, 0.5 * test_.dt);
        if (names.empty()) {
            names = a.names;
            coarse.assign(names.size(), {});
            fine.assign(names.size(), {});
        }
        for (std::size_t k = 0; k < names.size(); ++k) {
            coarse[k].push_back(a.values[k]);
            fine[k].push_back(b.values[k]);
        }
    }
    ReportTable table({"observable", std::format("mean at dt = {}", test_.dt),
                       std::format("mean at dt = {}", 0.5 * test_.dt), "relative change", "90 % interval", "verdict"});
    for (std::size_t k = 0; k < names.size(); ++k) {
        double mean_a = 0.0;
        double mean_b = 0.0;
        for (std::size_t r = 0; r < coarse[k].size(); ++r) {
            mean_a += coarse[k][r] / static_cast<double>(coarse[k].size());
            mean_b += fine[k][r] / static_cast<double>(fine[k].size());
        }
        Interval change;
        std::string verdict = "n/a (near zero)";
        if (std::isfinite(mean_a) && std::isfinite(mean_b) && std::abs(mean_b) > 1e-9) {
            change = paired_relative_change(coarse[k], fine[k], 0.90);
            const Verdict v = equivalence(change, kMargin);
            verdict = std::string(verdict_name(v));
            result.verdicts.emplace_back("dt: " + names[k], v);
        }
        table.row({names[k], number(mean_a), number(mean_b), number(change.value), interval_text(change), verdict});
    }
    result.markdown += table.markdown() + "\n";
    table.write_csv(out / "dt.csv");
    return result;
}

}  // namespace mnemo::validate

#include "validate/check_ladders.hpp"

#include <chrono>
#include <cmath>
#include <format>
#include <string>

#include "validate/ladder_reference.hpp"
#include "validate/run_observables.hpp"
#include "validate/sampler.hpp"

namespace mnemo::validate {
namespace {

constexpr std::size_t kMaxLength = 8;
constexpr std::size_t kBlocksPerReplica = 20;  // for the diagnostic of the block standard error only
constexpr std::size_t kLongestChecked = 5;     // R_n is judged for n = 2 .. 5, reported up to kMaxLength
constexpr double kLogPrecision = 0.1;          // pass: ln R_n within +-0.1 of ln(J_n / 2), 95 % interval
constexpr double kStraightPrecision = 0.03;

// ln R_n = ln <N_n> + (n - 1) ln V - n ln <N_1> from the column means of a LadderCounts table, for open
// ladders or rings of n motifs.
double log_ratio(const std::vector<double>& counts, std::size_t n, double volume, bool ring = false) {
    const std::size_t column = ring ? LadderCounts::ring_column(n, kMaxLength) : LadderCounts::open_column(n, kMaxLength);
    return std::log(counts[column]) + static_cast<double>(n - 1) * std::log(volume) -
           static_cast<double>(n) * std::log(counts[LadderCounts::open_column(1, kMaxLength)]);
}

// Intercept and slope of the least-squares line through (x_i, y_i).
std::pair<double, double> line_fit(const std::vector<double>& x, const std::vector<double>& y) {
    double mean_x = 0.0;
    double mean_y = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        mean_x += x[i];
        mean_y += y[i];
    }
    mean_x /= static_cast<double>(x.size());
    mean_y /= static_cast<double>(x.size());
    double sxy = 0.0;
    double sxx = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        sxy += (x[i] - mean_x) * (y[i] - mean_y);
        sxx += (x[i] - mean_x) * (x[i] - mean_x);
    }
    const double slope = sxy / sxx;
    return {mean_y - slope * mean_x, slope};
}

std::vector<const UnitTable*> pointers(const std::vector<UnitTable>& tables) {
    std::vector<const UnitTable*> out;
    for (const UnitTable& table : tables) {
        out.push_back(&table);
    }
    return out;
}

}  // namespace

LadderCheck::LadderCheck(LadderTest test, std::size_t threads, ValidationLog& log) : test_(std::move(test)) {
    const auto begin = std::chrono::steady_clock::now();
    const cli::Options& o = test_.densities.front().runs.options;
    const ReferenceModel model = reference_model(o);
    const std::uint64_t offset = test_.densities.front().runs.seed_offset;  // -validate-seed
    const SamplerSettings sampling{.samples = 20000, .sweeps_between = 20, .burn_in_sweeps = 5000, .seed = offset + 41};
    const LadderSettings settings{.max_length = kMaxLength,
                                  .trials = 256,
                                  .chains_per_batch = 2000,
                                  .batches = 64,
                                  .seed = offset + 51,
                                  .threads = threads};
    reference_ = ladder_integral_batches(model, o.force_field.bend.kappa_o, sampling, settings);
    log.line(std::format("# {}: cluster integrals in {:.1f} s", test_.name,
                         std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count()));
}

std::vector<Job> LadderCheck::jobs(const std::filesystem::path& out, ValidationLog& log) const {
    std::vector<Job> jobs;
    for (const LadderCase& density : test_.densities) {
        for (std::size_t r = 0; r < density.runs.replicas; ++r) {
            const cli::Options options = replica_options(out, density.runs, r);
            jobs.push_back({std::format("{}/r{}", density.name, r),
                            static_cast<double>(options.steps) *
                                static_cast<double>(options.system.chains * options.system.beads_per_chain),
                            [options, &log] { run_or_continue(options, log); }});
        }
    }
    return jobs;
}

CheckResult LadderCheck::analyze(const std::filesystem::path& out, bool with_runs) const {
    const LadderLayout layout{kMaxLength};
    std::string replicas;
    for (const LadderCase& density : test_.densities) {
        replicas += std::format("{}{}", replicas.empty() ? "" : ", ", density.runs.replicas);
    }
    CheckResult result;
    result.markdown = std::format(
        "## {}\n\n"
        "Molecules of one 4-bead O motif in a periodic box, no switching. An ideal mixture of ladders gives\n"
        "c_n = (J_n / 2) c_1^n for open ladders and c_n = (J_n^ring / 2n) c_1^n for rings, with the cluster\n"
        "integrals J_n of the reference Hamiltonian (Rosenbluth growth, 256 trials per molecule, every batch with\n"
        "its own pool of conformations). In the Oosawa form c_n = K2 K^(n-2) c_1^n, K2 = J2 / 2 and K = J3 / J2;\n"
        "the ratio J_n / (J2 K^(n-2)) shows how far the exact integrals are from it. MD: R_n = <N_n> V^(n-1) /\n"
        "<N_1>^n at each concentration ({} replicas), fitted by a line in the concentration; pass when the 95 %\n"
        "interval of (intercept - ln(J_n / 2)) holds 0 and is within +-{}, underpowered when it is wider (unless it\n"
        "lies wholly outside the tolerance). Intervals: the jackknife over the replicas and the reference batches,\n"
        "with t. SE blocks / replicas: the standard error from 20 blocks per replica taken as independent, over the\n"
        "one between replicas (a diagnostic, not used in the verdicts).\n\n",
        test_.title, replicas, kLogPrecision);

    // The reference.
    const auto j = [&](const auto& m, std::size_t n) { return m[layout.path(n)]; };
    ReportTable reference({"quantity", "value", "95 % interval"});
    const auto add_reference = [&](const std::string& name, const Estimator& f) {
        const Interval interval = jackknife({&reference_}, f, 0.95);
        reference.row({name, number(interval.value), interval_text(interval)});
    };
    for (std::size_t n = 2; n <= kMaxLength; ++n) {
        add_reference(std::format("J_{} (sigma^{})", n, 3 * (n - 1)), [&, n](const auto& m) { return j(m[0], n); });
    }
    add_reference("K2 = J2 / 2 (sigma^3)", [&](const auto& m) { return j(m[0], 2) / 2.0; });
    add_reference("K = J3 / J2 (sigma^3)", [&](const auto& m) { return j(m[0], 3) / j(m[0], 2); });
    for (std::size_t n = 4; n <= kMaxLength; ++n) {
        add_reference(std::format("J_{} / (J2 K^{})", n, n - 2), [&, n](const auto& m) {
            const double k = j(m[0], 3) / j(m[0], 2);
            return j(m[0], n) / (j(m[0], 2) * std::pow(k, static_cast<double>(n - 2)));
        });
    }
    for (std::size_t n = 3; n <= kMaxLength; ++n) {
        add_reference(std::format("J_{}^ring", n), [&, n](const auto& m) { return m[0][layout.ring(n)]; });
    }
    for (std::size_t k = 0; k < 2; ++k) {
        add_reference(std::format("straightness, inner motifs of {}-ladders", 3 + k), [&, k](const auto& m) {
            return m[0][layout.straight_sum(k)] / m[0][layout.vertices(k)];
        });
        add_reference(std::format("fraction above 0.5, {}-ladders", 3 + k), [&, k](const auto& m) {
            return m[0][layout.straight_count(k)] / m[0][layout.vertices(k)];
        });
    }
    result.markdown += "### Reference\n\n" + reference.markdown() + "\n";
    reference.write_csv(out / std::format("{}_reference.csv", test_.name));
    if (!with_runs) {
        return result;
    }

    // MD at every concentration: one unit per replica, and its blocks for the diagnostic.
    std::vector<UnitTable> counts;
    std::vector<UnitTable> count_blocks;
    std::vector<double> volume;
    std::vector<double> concentration;
    straightness_ = UnitTable(6);
    UnitTable straightness_blocks(6);
    for (const LadderCase& density : test_.densities) {
        UnitTable blocks(2 * kMaxLength);
        for (std::size_t r = 0; r < density.runs.replicas; ++r) {
            const std::filesystem::path dir = replica_dir(out, density.runs, r);
            LadderCounts observer(kMaxLength);
            blocks.append(integrate_events(dir / "events.mnm", density.runs.burn_in, density.runs.options.steps + 1,
                                           kBlocksPerReplica, observer));
            const UnitTable frames = ladder_straightness(dir / "traj.mnm", density.runs.burn_in,
                                                         density.runs.options.steps + 1, kBlocksPerReplica);
            straightness_blocks.append(frames);
            straightness_.append(frames.merged(kBlocksPerReplica));
        }
        counts.push_back(blocks.merged(kBlocksPerReplica));
        count_blocks.push_back(std::move(blocks));
        volume.push_back(run_box(density.runs.options).volume());
        concentration.push_back(density.concentration);
    }
    const std::vector<const UnitTable*> tables = pointers(counts);
    const std::vector<const UnitTable*> block_tables = pointers(count_blocks);
    std::vector<const UnitTable*> with_reference = tables;
    with_reference.push_back(&reference_);

    ReportTable per_density({"n", "c (sigma^-3)", "ln R_n (MD)", "95 % interval", "<N_n> per box"});
    for (std::size_t n = 2; n <= kMaxLength; ++n) {
        for (std::size_t d = 0; d < counts.size(); ++d) {
            const Interval r =
                jackknife({&counts[d]}, [&, n, d](const auto& m) { return log_ratio(m[0], n, volume[d]); }, 0.95);
            const double mean_count = counts[d].means()[LadderCounts::open_column(n, kMaxLength)];
            per_density.row({std::to_string(n), number(concentration[d]), number(r.value), interval_text(r),
                             number(mean_count)});
        }
    }
    ReportTable fits({"ladder", "ideal ln R", "intercept (MD)", "intercept - ideal", "95 % interval",
                      "slope (sigma^3)", "slope interval", "SE blocks / replicas", "verdict"});
    // Open ladders against ln(J_n / 2), rings against ln(J_n^ring / 2n). Rings are judged only where the
    // reference knows them to +-10 %.
    struct Series {
        std::size_t n;
        bool ring;
    };
    std::vector<Series> series;
    for (std::size_t n = 2; n <= kMaxLength; ++n) {
        series.push_back({n, false});
    }
    series.push_back({3, true});
    series.push_back({4, true});
    for (const auto& [n, ring] : series) {
        const auto ideal_of = [&, n, ring](const std::vector<double>& m) {
            return ring ? std::log(m[layout.ring(n)] / (2.0 * static_cast<double>(n))) : std::log(j(m, n) / 2.0);
        };
        const auto fitted = [&, n, ring](const auto& m) {
            std::vector<double> y;
            for (std::size_t d = 0; d < counts.size(); ++d) {
                y.push_back(log_ratio(m[d], n, volume[d], ring));
            }
            return line_fit(concentration, y);
        };
        const std::size_t last = counts.size();
        const Interval ideal = jackknife({&reference_}, [&](const auto& m) { return ideal_of(m[0]); }, 0.95);
        const Estimator intercept_of = [&](const auto& m) { return fitted(m).first; };
        const Interval intercept = jackknife(tables, intercept_of, 0.95);
        const Interval intercept_blocks = jackknife(block_tables, intercept_of, 0.95);
        const Interval deviation =
            jackknife(with_reference, [&](const auto& m) { return fitted(m).first - ideal_of(m[last]); }, 0.95);
        const Interval slope = jackknife(tables, [&](const auto& m) { return fitted(m).second; }, 0.95);
        const Verdict verdict = agreement(deviation, kLogPrecision);
        const bool judged = ring ? 0.5 * (ideal.high - ideal.low) < kLogPrecision : n <= kLongestChecked;
        const std::string name = std::format("{} {}", ring ? "ring of" : "open,", n);
        fits.row({name, number(ideal.value), number(intercept.value), number(deviation.value), interval_text(deviation),
                  number(slope.value), interval_text(slope), number(intercept_blocks.se / intercept.se),
                  judged ? std::string(verdict_name(verdict)) : "(reported)"});
        if (judged) {
            result.verdicts.emplace_back(std::format("{} ln R ({}) at c -> 0", test_.name, name), verdict);
        }
    }

    // Rings at the lowest concentration: counted against (J_n^ring / 2n) c_1^n V.
    const std::vector<double> lowest = counts.front().means();
    const std::vector<double> ref_means = reference_.means();
    const double c1 = lowest[LadderCounts::open_column(1, kMaxLength)] / volume.front();
    double rings_md = 0.0;
    double rings_ideal = 0.0;
    for (std::size_t n = 3; n <= kMaxLength + 1; ++n) {
        rings_md += lowest[LadderCounts::ring_column(n, kMaxLength)];
        if (n <= kMaxLength) {
            rings_ideal += ref_means[layout.ring(n)] / (2.0 * static_cast<double>(n)) *
                           std::pow(c1, static_cast<double>(n)) * volume.front();
        }
    }

    // Straightness of inner motifs, every concentration pooled.
    ReportTable straight({"ladders", "quantity", "MD", "MD 95 % interval", "reference", "MD - reference",
                          "interval", "SE blocks / replicas", "verdict"});
    const std::vector<const UnitTable*> both{&straightness_, &reference_};
    for (std::size_t k = 0; k < 2; ++k) {
        for (const bool fraction : {false, true}) {
            const std::size_t md_column = 3 * k + (fraction ? 2 : 1);
            const std::size_t ref_column = fraction ? layout.straight_count(k) : layout.straight_sum(k);
            const auto md_value = [=](const auto& m) { return m[md_column] / m[3 * k]; };
            const auto ref_value = [&, k, ref_column](const auto& m) { return m[ref_column] / m[layout.vertices(k)]; };
            const Estimator measured_of = [&](const auto& m) { return md_value(m[0]); };
            const Interval measured = jackknife({&straightness_}, measured_of, 0.95);
            const Interval by_blocks = jackknife({&straightness_blocks}, measured_of, 0.95);
            const Interval difference =
                jackknife(both, [&](const auto& m) { return md_value(m[0]) - ref_value(m[1]); }, 0.95);
            const Verdict verdict = agreement(difference, kStraightPrecision);
            const std::string what = fraction ? "fraction above 0.5" : "mean straightness";
            straight.row({std::format("{} motifs", 3 + k), what, number(measured.value), interval_text(measured),
                          number(ref_value(ref_means)), number(difference.value), interval_text(difference),
                          number(by_blocks.se / measured.se), std::string(verdict_name(verdict))});
            result.verdicts.emplace_back(std::format("{} {} of {}-ladders", test_.name, what, 3 + k), verdict);
        }
    }

    result.markdown += "### MD: ln R_n at each concentration\n\n" + per_density.markdown() + "\n";
    result.markdown += "### MD: the line in the concentration against the ideal mixture\n\n" + fits.markdown() + "\n";
    result.markdown += std::format(
        "Rings at the lowest concentration: {} per box in MD, {} for an ideal mixture of rings of up to {} motifs.\n\n",
        number(rings_md), number(rings_ideal), kMaxLength);
    result.markdown += "### Straightness of inner motifs (all concentrations)\n\n" + straight.markdown() + "\n";
    per_density.write_csv(out / std::format("{}_densities.csv", test_.name));
    fits.write_csv(out / std::format("{}.csv", test_.name));
    straight.write_csv(out / std::format("{}_straightness.csv", test_.name));
    return result;
}

CheckResult contrast_control_with_ordered(const UnitTable& control, const UnitTable& ordered) {
    const Interval difference = jackknife(
        {&control, &ordered}, [](const auto& m) { return m[0][1] / m[0][0] - m[1][1] / m[1][0]; }, 0.95);
    Verdict verdict = Verdict::kInconclusive;
    if (difference.high < 0.0) {
        verdict = Verdict::kPass;
    } else if (difference.low >= 0.0) {
        verdict = Verdict::kFail;
    }
    CheckResult result;
    result.markdown = std::format(
        "## T6 against T5\n\nMean straightness of the inner motif of 3-ladders, control minus ordered: {} (95 % "
        "interval {}): {}. The control architecture must not make straight ladders.\n\n",
        number(difference.value), interval_text(difference), verdict_name(verdict));
    result.verdicts.emplace_back("T6 less straight than T5", verdict);
    return result;
}

}  // namespace mnemo::validate

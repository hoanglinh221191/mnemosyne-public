#include "validate/check_pairs.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <format>
#include <map>
#include <numbers>
#include <string>

#include "validate/pair_reference.hpp"
#include "validate/run_observables.hpp"
#include "validate/sampler.hpp"

namespace mnemo::validate {
namespace {

constexpr std::size_t kBlocksPerReplica = 20;  // for the diagnostic of the block standard error only
constexpr double kPrecision = 0.02;            // pass: the deviation's 95 % interval holds 0 and is at most +-2 %
constexpr double kClassPrecision = 0.05;

// Everything the reference of a case depends on.
std::string reference_key(const PairCase& c) {
    const cli::Options& o = c.runs.options;
    const forces::ForceFieldParams& f = o.force_field;
    const stickers::StickerParams& s = o.stickers;
    std::string key = std::format("{}|{}|{:.17g}|{:.17g}", c.z, c.switching, o.system.density, o.integrator.kt);
    for (const double value : {f.wca.epsilon, f.wca.sigma, f.fene.k, f.fene.r0, f.bend.kappa_spacer, f.bend.kappa_d,
                               f.bend.kappa_o, f.bend.delta, s.link_flat, s.link_nu, s.link_r0, s.well_center,
                               s.well_width, s.eps_dd, s.eps_do, s.eps_oo, s.a0, s.g_bind, s.dg0, s.delta}) {
        key += std::format("|{:.17g}", value);
    }
    return key;
}

// The eight state probabilities, index z_a + 2 z_b + 4 bound, of the switching case from the column means
// of its reference tables (dd, mixed, oo, switching).
std::array<double, 8> state_probabilities(const std::vector<double>& dd, const std::vector<double>& mixed,
                                          const std::vector<double>& oo, const std::vector<double>& switching,
                                          double ball, double volume, double dg0, double kt) {
    double reduced_switch = dg0 / kt;  // beta (F_O - F_D) + beta dg0 per O motif
    for (const double gap : switching) {
        reduced_switch += gap;
    }
    const double per_o = std::exp(-reduced_switch);
    std::array<double, 8> weights{};
    double total = 0.0;
    for (int s = 0; s < 8; ++s) {
        const int z_a = s & 1;
        const int z_b = (s >> 1) & 1;
        const bool bound = (s & 4) != 0;
        const std::vector<double>& table = z_a + z_b == 0 ? dd : (z_a + z_b == 1 ? mixed : oo);
        const double integral = bound ? ball * table[0] : volume * table[1];
        weights[static_cast<std::size_t>(s)] = std::pow(per_o, z_a + z_b) * integral;
        total += weights[static_cast<std::size_t>(s)];
    }
    for (double& w : weights) {
        w /= total;
    }
    return weights;
}

// The state fractions of a case's runs: kBlocksPerReplica blocks of every replica, one after the other.
UnitTable run_blocks(const PairCase& c, const std::filesystem::path& out) {
    UnitTable table(8);
    for (std::size_t r = 0; r < c.runs.replicas; ++r) {
        PairStates states;
        table.append(integrate_events(replica_dir(out, c.runs, r) / "events.mnm", c.runs.burn_in, c.runs.options.steps,
                                      kBlocksPerReplica, states));
    }
    return table;
}

double bound_fraction(const std::vector<double>& states) { return states[4] + states[5] + states[6] + states[7]; }

}  // namespace

PairCheck::PairCheck(std::vector<PairCase> cases, std::size_t threads, ValidationLog& log) : cases_(std::move(cases)) {
    std::map<std::string, std::size_t> done;
    for (std::size_t i = 0; i < cases_.size(); ++i) {
        const PairCase& c = cases_[i];
        const std::string key = reference_key(c);
        if (const auto found = done.find(key); found != done.end()) {
            references_.push_back(references_[found->second]);
            log.line(std::format("# T4 {}: the reference of {}", c.name, cases_[found->second].name));
            continue;
        }
        const auto begin = std::chrono::steady_clock::now();
        const cli::Options& o = c.runs.options;
        const ReferenceModel model = reference_model(o);
        const core::Box box = run_box(o);
        Reference reference;
        reference.ball = 4.0 / 3.0 * std::numbers::pi * std::pow(o.stickers.link_r0, 3);
        reference.volume = box.volume();
        // Every table draws its own pools and samples, so the tables are independent, as their intervals take
        // them to be. The seeds move with -validate-seed.
        const std::uint64_t offset = c.runs.seed_offset;
        const auto pool = [&](std::uint8_t z, std::uint64_t seed) {
            return PoolSpec{.z = z,
                            .kappa = z != 0 ? o.force_field.bend.kappa_o : o.force_field.bend.kappa_d,
                            .sampling = {.samples = 20000, .sweeps_between = 20, .burn_in_sweeps = 5000,
                                         .seed = offset + seed + i}};
        };
        const auto integrals = [&](std::uint64_t seed) {
            return IntegralSettings{
                .batches = 64, .samples_per_batch = 100000, .seed = offset + seed + i, .threads = threads};
        };
        if (c.switching || c.z == 0) {
            reference.dd = pair_integral_batches(model, pool(0, 11), pool(0, 11), box, integrals(21));
        }
        if (c.switching || c.z != 0) {
            reference.oo = pair_integral_batches(model, pool(1, 1011), pool(1, 1011), box, integrals(121));
        }
        if (c.switching) {
            reference.mixed = pair_integral_batches(model, pool(0, 2011), pool(1, 3011), box, integrals(221));
            const SamplerSettings stage{
                .samples = 2500, .sweeps_between = 20, .burn_in_sweeps = 2000, .seed = offset + 31 + i};
            reference.switching = switch_free_energy_batches(model, o.force_field.bend.kappa_d,
                                                             o.force_field.bend.kappa_o, 12, stage, 16, threads);
        }
        references_.push_back(std::move(reference));
        done.emplace(key, i);
        log.line(std::format("# T4 {}: reference integrals in {:.1f} s", c.name,
                             std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count()));
    }
}

std::vector<Job> PairCheck::jobs(const std::filesystem::path& out, ValidationLog& log) const {
    std::vector<Job> jobs;
    for (const PairCase& c : cases_) {
        for (std::size_t r = 0; r < c.runs.replicas; ++r) {
            const cli::Options options = replica_options(out, c.runs, r);
            jobs.push_back({std::format("{}/r{}", c.name, r),
                            static_cast<double>(options.steps) * static_cast<double>(kMolecule.beads * 2),
                            [options, &log] { run_or_continue(options, log); }});
        }
    }
    return jobs;
}

CheckResult PairCheck::analyze(const std::filesystem::path& out, bool with_runs) const {
    CheckResult result;
    result.markdown =
        "## T4: two free motifs\n\n"
        "Two molecules of one 4-bead motif in a periodic box of edge 8 sigma. In the box, exactly,\n"
        "P(bound) / P(free) = J2 / (V - B), with J2 the integral over sticker separations within R_link of\n"
        "exp(-(U_edge + U_wca) / kT) and V - B that of exp(-U_wca / kT) over the box, averaged over the\n"
        "molecules' conformations and orientations (Monte Carlo on the reference Hamiltonian). With switching\n"
        "the eight states (z_a, z_b, edge) weigh Omega(z_a) Omega(z_b) exp(-dg0 (z_a + z_b) / kT) times J2 or\n"
        "V - B, Omega(O) / Omega(D) = exp(-beta (F_O - F_D)) by Bennett's ratio over the bending constant.\n"
        "Intervals: the jackknife over the replicas of the runs and the batches of the references, with t.\n"
        "Pass: the 95 % interval of the relative deviation holds 0 and is within +-2 % (classes of the\n"
        "switching case: Bonferroni over six, within +-5 %); underpowered when it is wider, unless it lies\n"
        "wholly outside the tolerance. SE blocks / replicas: the standard error from 20 blocks per replica\n"
        "taken as independent, over the one between replicas (a diagnostic, not used in the verdicts).\n\n";
    ReportTable references({"case", "quantity", "value", "95 % interval"});
    ReportTable comparisons({"case", "quantity", "MD", "MD 95 % interval", "reference", "deviation",
                             "deviation interval", "SE blocks / replicas", "verdict"});
    std::map<std::string, UnitTable> tables;  // the replicas of each case
    for (std::size_t i = 0; i < cases_.size(); ++i) {
        const PairCase& c = cases_[i];
        const Reference& ref = references_[i];
        const double ball = ref.ball;
        const double volume = ref.volume;
        if (!c.switching) {
            const UnitTable& pair = c.z != 0 ? ref.oo : ref.dd;
            const auto p_ref = [ball, volume](const std::vector<double>& m) {
                return ball * m[0] / (ball * m[0] + volume * m[1]);
            };
            const Interval j2 = jackknife({&pair}, [ball](const auto& m) { return ball * m[0][0]; }, 0.95);
            const Interval free = jackknife({&pair}, [volume](const auto& m) { return volume * m[0][1]; }, 0.95);
            const Interval reference = jackknife({&pair}, [&](const auto& m) { return p_ref(m[0]); }, 0.95);
            references.row({c.name, "J2 (sigma^3)", number(j2.value), interval_text(j2)});
            references.row({c.name, "V - B (sigma^3)", number(free.value), interval_text(free)});
            references.row({c.name, "P(bound)", number(reference.value), interval_text(reference)});
            if (!with_runs) {
                continue;
            }
            const UnitTable blocks = run_blocks(c, out);
            const UnitTable& md = tables.emplace(c.name, blocks.merged(kBlocksPerReplica)).first->second;
            const Estimator bound = [](const auto& m) { return bound_fraction(m[0]); };
            const Interval measured = jackknife({&md}, bound, 0.95);
            const Interval by_blocks = jackknife({&blocks}, bound, 0.95);
            const Interval deviation = jackknife(
                {&md, &pair}, [&](const auto& m) { return bound_fraction(m[0]) / p_ref(m[1]) - 1.0; }, 0.95);
            const Verdict verdict = agreement(deviation, kPrecision);
            comparisons.row({c.name, "P(bound)", number(measured.value), interval_text(measured),
                             number(reference.value), number(deviation.value), interval_text(deviation),
                             number(by_blocks.se / measured.se), std::string(verdict_name(verdict))});
            result.verdicts.emplace_back(std::format("T4 {} ({})", c.name, c.label), verdict);
            continue;
        }

        const double dg0 = c.runs.options.stickers.dg0;
        const double kt = c.runs.options.integrator.kt;
        const auto probabilities = [&](const auto& m, std::size_t first) {
            return state_probabilities(m[first], m[first + 1], m[first + 2], m[first + 3], ball, volume, dg0, kt);
        };
        const Interval free_energy = jackknife(
            {&ref.switching},
            [](const auto& m) {
                double sum = 0.0;
                for (const double gap : m[0]) {
                    sum += gap;
                }
                return sum;
            },
            0.95);
        references.row({c.name, "beta (F_O - F_D)", number(free_energy.value), interval_text(free_energy)});
        struct Class {
            std::string name;
            std::vector<int> states;
            std::vector<double> weights;  // of each state in the class
            bool summary = false;
        };
        const std::vector<Class> classes{
            {"free D-D", {0}, {1.0}},
            {"free D-O", {1, 2}, {1.0, 1.0}},
            {"free O-O", {3}, {1.0}},
            {"bound D-D", {4}, {1.0}},
            {"bound D-O", {5, 6}, {1.0, 1.0}},
            {"bound O-O", {7}, {1.0}},
            {"P(bound)", {4, 5, 6, 7}, {1.0, 1.0, 1.0, 1.0}, true},
            {"s (O fraction)", {1, 2, 3, 5, 6, 7}, {0.5, 0.5, 1.0, 0.5, 0.5, 1.0}, true},
        };
        const auto share = [](const Class& k, const auto& p) {
            double sum = 0.0;
            for (std::size_t j = 0; j < k.states.size(); ++j) {
                sum += k.weights[j] * p[static_cast<std::size_t>(k.states[j])];
            }
            return sum;
        };
        const std::vector<const UnitTable*> reference_tables{&ref.dd, &ref.mixed, &ref.oo, &ref.switching};
        for (const Class& k : classes) {
            const Interval reference = jackknife(
                reference_tables, [&](const auto& m) { return share(k, probabilities(m, 0)); }, 0.95);
            references.row({c.name, k.name, number(reference.value), interval_text(reference)});
        }
        if (!with_runs) {
            continue;
        }
        const UnitTable blocks = run_blocks(c, out);
        const UnitTable& md = tables.emplace(c.name, blocks.merged(kBlocksPerReplica)).first->second;
        const std::vector<const UnitTable*> all{&md, &ref.dd, &ref.mixed, &ref.oo, &ref.switching};
        for (const Class& k : classes) {
            const double level = k.summary ? 0.95 : 1.0 - 0.05 / 6.0;
            const Estimator fraction = [&](const auto& m) { return share(k, m[0]); };
            const Interval measured = jackknife({&md}, fraction, level);
            const Interval by_blocks = jackknife({&blocks}, fraction, level);
            const Interval deviation = jackknife(
                all, [&](const auto& m) { return share(k, m[0]) / share(k, probabilities(m, 1)) - 1.0; }, level);
            const double reference = share(k, probabilities(std::vector<std::vector<double>>{
                                                                md.means(), ref.dd.means(), ref.mixed.means(),
                                                                ref.oo.means(), ref.switching.means()},
                                                            1));
            const Verdict verdict = agreement(deviation, k.summary ? kPrecision : kClassPrecision);
            comparisons.row({c.name, k.name, number(measured.value), interval_text(measured), number(reference),
                             number(deviation.value), interval_text(deviation), number(by_blocks.se / measured.se),
                             std::string(verdict_name(verdict))});
            result.verdicts.emplace_back(std::format("T4 {} {}", c.name, k.name), verdict);
        }
    }
    result.markdown += "### References\n\n" + references.markdown() + "\n";
    references.write_csv(out / "t4_reference.csv");
    if (!with_runs) {
        return result;
    }
    result.markdown += "### MD against the references\n\n" + comparisons.markdown() + "\n";
    comparisons.write_csv(out / "t4.csv");

    // The time step: the bound fraction of the O-O case at dt and dt / 2 (paired by nothing but the
    // Hamiltonian; each also stands against its exact reference above).
    const auto t4b = tables.find("t4b");
    const auto half = tables.find("t4b_dt0.0025");
    if (t4b != tables.end() && half != tables.end()) {
        const Interval change = jackknife(
            {&t4b->second, &half->second},
            [](const auto& m) { return bound_fraction(m[0]) / bound_fraction(m[1]) - 1.0; }, 0.90);
        const Verdict verdict = equivalence(change, 0.05);
        result.markdown += std::format(
            "### Time step\n\nP(bound) of t4b at dt = 0.005 against dt = 0.0025: relative change {} (90 % interval "
            "{}), {} at a margin of +-5 %. The rows t4b_dt0.01 and t4b_dt0.0025 above give each time step's deviation "
            "from the exact reference.\n\n",
            number(change.value), interval_text(change), verdict_name(verdict));
        result.verdicts.emplace_back("T4 dt: t4b at 0.005 against 0.0025", verdict);
    }
    return result;
}

}  // namespace mnemo::validate

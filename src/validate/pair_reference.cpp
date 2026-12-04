#include "validate/pair_reference.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <vector>

#include "validate/parallel.hpp"

namespace mnemo::validate {
namespace {

constexpr std::uint64_t kPairStream = 0x7061697200000000ULL;  // "pair", plus the batch index
constexpr std::uint64_t kPoolSeed = 0x70616972706f6f6cULL;    // "pairpool", plus the batch index
constexpr std::uint64_t kStageSeed = 0x7374616765000000ULL;   // "stage", plus batch and stage

std::size_t random_index(rng::Pcg32& random, std::size_t size) noexcept {
    return std::min(static_cast<std::size_t>(random.next_unit() * static_cast<double>(size)), size - 1);
}

}  // namespace

UnitTable pair_integral_batches(const ReferenceModel& model, const PoolSpec& a, const PoolSpec& b,
                                const core::Box& box, const IntegralSettings& settings) {
    if (a.sampling.samples == 0 || b.sampling.samples == 0) {
        throw std::invalid_argument("pair integrals need conformations of both molecules");
    }
    const bool alike = a.kappa == b.kappa && a.sampling.seed == b.sampling.seed &&
                       a.sampling.samples == b.sampling.samples && a.sampling.sweeps_between == b.sampling.sweeps_between &&
                       a.sampling.burn_in_sweeps == b.sampling.burn_in_sweeps;
    const auto pool_of = [&](const PoolSpec& spec, std::size_t batch) {
        SamplerSettings own = spec.sampling;
        own.seed = spec.sampling.seed ^ (kPoolSeed + batch);
        return sample_molecule(model, spec.kappa, own);
    };
    const double beta = 1.0 / model.kt;
    const double radius = model.stickers.link_r0;
    std::vector<std::array<double, 2>> rows(settings.batches);
    parallel_for(settings.batches, settings.threads, [&](std::size_t batch) {
        const ConformationPool pool_a = pool_of(a, batch);
        std::optional<ConformationPool> own_b;
        if (!alike) {
            own_b = pool_of(b, batch);
        }
        const ConformationPool& pool_b = alike ? pool_a : *own_b;
        rng::Pcg32 random(settings.seed, kPairStream + batch);
        std::vector<Vec> x_a(pool_a.beads());
        std::vector<Vec> x_b(pool_b.beads());
        double bonded = 0.0;
        double free = 0.0;
        for (std::size_t sample = 0; sample < settings.samples_per_batch; ++sample) {
            place(pool_a[random_index(random, pool_a.size())], random_rotation(random), {0.0, 0.0, 0.0}, x_a);
            place(pool_b[random_index(random, pool_b.size())], random_rotation(random), random_in_ball(random, radius),
                  x_b);
            bonded += std::exp(-beta * (edge_energy(model, x_a, x_b, a.z, b.z, &box) + wca_between(model, x_a, x_b, &box)));

            place(pool_a[random_index(random, pool_a.size())], random_rotation(random), {0.0, 0.0, 0.0}, x_a);
            const Vec s{box.lx * (random.next_unit() - 0.5), box.ly * (random.next_unit() - 0.5),
                        box.lz * (random.next_unit() - 0.5)};
            place(pool_b[random_index(random, pool_b.size())], random_rotation(random), s, x_b);
            free += std::exp(-beta * wca_between(model, x_a, x_b, &box));
        }
        const auto n = static_cast<double>(settings.samples_per_batch);
        rows[batch] = {bonded / n, free / n};
    });
    UnitTable table(2);
    for (const auto& row : rows) {
        table.add(row);
    }
    return table;
}

double bennett(const std::vector<double>& w_forward, const std::vector<double>& w_reverse) {
    if (w_forward.empty() || w_forward.size() != w_reverse.size()) {
        throw std::invalid_argument("Bennett's ratio here needs equal, non-empty samples");
    }
    const auto balance = [&](double d) {
        double forward = 0.0;
        double reverse = 0.0;
        for (const double w : w_forward) {
            forward += 1.0 / (1.0 + std::exp(w - d));
        }
        for (const double w : w_reverse) {
            reverse += 1.0 / (1.0 + std::exp(w + d));
        }
        return forward - reverse;  // increases with d
    };
    double low = -200.0;
    double high = 200.0;
    for (int iteration = 0; iteration < 200 && high - low > 1e-13; ++iteration) {
        const double middle = 0.5 * (low + high);
        (balance(middle) < 0.0 ? low : high) = middle;
    }
    return 0.5 * (low + high);
}

UnitTable switch_free_energy_batches(const ReferenceModel& model, double kappa_d, double kappa_o, std::size_t stages,
                                     const SamplerSettings& per_stage, std::size_t batches, std::size_t threads) {
    if (stages == 0 || batches == 0) {
        throw std::invalid_argument("the switch free energy needs stages and batches");
    }
    std::vector<double> kappa(stages + 1);
    for (std::size_t k = 0; k <= stages; ++k) {
        const double u = std::log(kappa_d + 1.0) +
                         (std::log(kappa_o + 1.0) - std::log(kappa_d + 1.0)) * static_cast<double>(k) /
                             static_cast<double>(stages);
        kappa[k] = k == 0 ? kappa_d : (k == stages ? kappa_o : std::exp(u) - 1.0);
    }
    // Bending shape factors of every (batch, constant) chain.
    std::vector<std::vector<double>> shapes(batches * (stages + 1));
    parallel_for(shapes.size(), threads, [&](std::size_t job) {
        SamplerSettings settings = per_stage;
        settings.seed = per_stage.seed ^ (kStageSeed + job);
        const ConformationPool pool = sample_molecule(model, kappa[job % (stages + 1)], settings);
        shapes[job].resize(pool.size());
        for (std::size_t i = 0; i < pool.size(); ++i) {
            shapes[job][i] = pool.bend_shape(i);
        }
    });
    const double beta = 1.0 / model.kt;
    UnitTable table(stages);
    std::vector<double> row(stages);
    std::vector<double> forward;
    std::vector<double> reverse;
    for (std::size_t batch = 0; batch < batches; ++batch) {
        for (std::size_t k = 0; k < stages; ++k) {
            const double step = beta * (kappa[k + 1] - kappa[k]);
            const std::vector<double>& from = shapes[batch * (stages + 1) + k];
            const std::vector<double>& to = shapes[batch * (stages + 1) + k + 1];
            forward.resize(from.size());
            reverse.resize(to.size());
            std::transform(from.begin(), from.end(), forward.begin(), [step](double s) { return step * s; });
            std::transform(to.begin(), to.end(), reverse.begin(), [step](double s) { return -step * s; });
            row[k] = bennett(forward, reverse);
        }
        table.add(row);
    }
    return table;
}

}  // namespace mnemo::validate

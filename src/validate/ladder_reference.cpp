#include "validate/ladder_reference.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "validate/parallel.hpp"

namespace mnemo::validate {
namespace {

constexpr std::uint64_t kLadderStream = 0x6c61646465720000ULL;  // "ladder", plus the batch index
constexpr std::uint64_t kPoolSeed = 0x6c6164706f6f6c00ULL;      // "ladpool", plus the batch index
constexpr std::uint8_t kOrdered = 1;

std::size_t random_index(rng::Pcg32& random, std::size_t size) noexcept {
    return std::min(static_cast<std::size_t>(random.next_unit() * static_cast<double>(size)), size - 1);
}

double distance(const Vec& a, const Vec& b) noexcept {
    const double dx = a[0] - b[0];
    const double dy = a[1] - b[1];
    const double dz = a[2] - b[2];
    return std::sqrt(dx * dx + dy * dy + dz * dz);
}

}  // namespace

UnitTable ladder_integral_batches(const ReferenceModel& model, double kappa_motif, const SamplerSettings& sampling,
                                  const LadderSettings& settings) {
    if (sampling.samples == 0 || settings.max_length < 2 || settings.trials == 0) {
        throw std::invalid_argument("ladder integrals need conformations, ladders of two or more and trials");
    }
    const LadderLayout layout{settings.max_length};
    const double beta = 1.0 / model.kt;
    const double radius = model.stickers.link_r0;
    const double ball = 4.0 / 3.0 * std::numbers::pi * radius * radius * radius;
    // The range of the non-bonded pair: the WCA core, or the attraction's cutoff when it is on.
    const double wca_reach = model.backbone.attraction.lambda > 0.0 ? model.backbone.attraction.cutoff
                                                                    : 1.1224620483093729814 * model.backbone.wca.sigma;
    const std::size_t beads = model.shape.beads;
    const std::size_t sticker = model.shape.sticker;

    std::vector<std::vector<double>> rows(settings.batches, std::vector<double>(layout.columns(), 0.0));
    parallel_for(settings.batches, settings.threads, [&](std::size_t batch) {
        SamplerSettings own = sampling;
        own.seed = sampling.seed ^ (kPoolSeed + batch);
        const ConformationPool pool = sample_molecule(model, kappa_motif, own);
        rng::Pcg32 random(settings.seed, kLadderStream + batch);
        std::vector<double>& sums = rows[batch];
        std::vector<std::vector<Vec>> chain(settings.max_length, std::vector<Vec>(beads));
        std::vector<double> extent(settings.max_length);
        std::vector<std::vector<Vec>> trial(settings.trials, std::vector<Vec>(beads));
        std::vector<double> trial_extent(settings.trials);
        std::vector<double> weight(settings.trials);

        for (std::size_t c = 0; c < settings.chains_per_batch; ++c) {
            const std::size_t first = random_index(random, pool.size());
            place(pool[first], random_rotation(random), {0.0, 0.0, 0.0}, chain[0]);
            extent[0] = pool.extent(first);
            double chain_weight = 1.0;
            sums[layout.path(1)] += 1.0;
            for (std::size_t k = 1; k < settings.max_length; ++k) {
                const Vec& anchor = chain[k - 1][sticker];
                double total = 0.0;
                for (std::size_t t = 0; t < settings.trials; ++t) {
                    const std::size_t i = random_index(random, pool.size());
                    const Vec offset = random_in_ball(random, radius);
                    place(pool[i], random_rotation(random), {anchor[0] + offset[0], anchor[1] + offset[1],
                                                             anchor[2] + offset[2]}, trial[t]);
                    trial_extent[t] = pool.extent(i);
                    double energy = edge_energy(model, chain[k - 1], trial[t], kOrdered, kOrdered, nullptr);
                    if (k >= 2) {
                        energy += triplet_energy(model, chain[k - 1], chain[k - 2], trial[t], nullptr);
                    }
                    for (std::size_t j = 0; j < k && std::isfinite(energy); ++j) {
                        if (distance(chain[j][sticker], trial[t][sticker]) < extent[j] + trial_extent[t] + wca_reach) {
                            energy += wca_between(model, chain[j], trial[t], nullptr);
                        }
                    }
                    weight[t] = std::exp(-beta * energy);
                    total += weight[t];
                }
                if (!(total > 0.0)) {
                    break;  // the chain cannot grow: its weight is zero at every longer length
                }
                chain_weight *= ball * total / static_cast<double>(settings.trials);
                double pick = random.next_unit() * total;
                std::size_t chosen = 0;
                for (std::size_t t = 0; t < settings.trials; ++t) {
                    if (weight[t] > 0.0) {
                        chosen = t;
                        if (pick < weight[t]) {
                            break;
                        }
                        pick -= weight[t];
                    }
                }
                chain[k] = trial[chosen];
                extent[k] = trial_extent[chosen];
                const std::size_t n = k + 1;
                sums[layout.path(n)] += chain_weight;
                if (n >= 3) {
                    const double closing = edge_energy(model, chain[k], chain[0], kOrdered, kOrdered, nullptr);
                    if (std::isfinite(closing)) {
                        const double energy = closing + triplet_energy(model, chain[0], chain[1], chain[k], nullptr) +
                                              triplet_energy(model, chain[k], chain[k - 1], chain[0], nullptr);
                        sums[layout.ring(n)] += chain_weight * std::exp(-beta * energy);
                    }
                }
                if (n == 3 || n == 4) {
                    const std::size_t which = n - 3;
                    for (std::size_t v = 1; v + 1 < n; ++v) {
                        const double s = straightness(model, chain[v], chain[v - 1], chain[v + 1], nullptr);
                        sums[layout.vertices(which)] += chain_weight;
                        sums[layout.straight_sum(which)] += chain_weight * s;
                        sums[layout.straight_count(which)] += s > 0.5 ? chain_weight : 0.0;
                    }
                }
            }
        }
        for (double& sum : sums) {
            sum /= static_cast<double>(settings.chains_per_batch);
        }
    });
    UnitTable table(layout.columns());
    for (const std::vector<double>& row : rows) {
        table.add(row);
    }
    return table;
}

}  // namespace mnemo::validate

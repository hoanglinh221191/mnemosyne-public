#include "validate/sampler.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace mnemo::validate {
namespace {

constexpr std::uint64_t kSamplerStream = 0x6d6f6c6563756c65ULL;  // "molecule"
constexpr double kTargetAcceptance = 0.4;

}  // namespace

void ConformationPool::add(std::span<const Vec> x, double bend_shape) {
    if (x.size() != beads_) {
        throw std::invalid_argument("a conformation does not have the pool's bead count");
    }
    double extent2 = 0.0;
    for (const Vec& p : x) {
        extent2 = std::max(extent2, p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
    }
    positions_.insert(positions_.end(), x.begin(), x.end());
    shapes_.push_back(bend_shape);
    extents_.push_back(std::sqrt(extent2));
}

Rotation random_rotation(rng::Pcg32& random) noexcept {
    const double u1 = random.next_unit();
    const double u2 = 2.0 * std::numbers::pi * random.next_unit();
    const double u3 = 2.0 * std::numbers::pi * random.next_unit();
    const double a = std::sqrt(1.0 - u1);
    const double b = std::sqrt(u1);
    const double w = a * std::sin(u2);
    const double x = a * std::cos(u2);
    const double y = b * std::sin(u3);
    const double z = b * std::cos(u3);
    return {1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w),       2.0 * (x * z + y * w),
            2.0 * (x * y + z * w),       1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w),
            2.0 * (x * z - y * w),       2.0 * (y * z + x * w),       1.0 - 2.0 * (x * x + y * y)};
}

Vec random_in_ball(rng::Pcg32& random, double radius) noexcept {
    while (true) {
        const Vec p{2.0 * random.next_unit() - 1.0, 2.0 * random.next_unit() - 1.0, 2.0 * random.next_unit() - 1.0};
        if (p[0] * p[0] + p[1] * p[1] + p[2] * p[2] < 1.0) {
            return {radius * p[0], radius * p[1], radius * p[2]};
        }
    }
}

void place(std::span<const Vec> x, const Rotation& r, const Vec& origin, std::span<Vec> out) noexcept {
    for (std::size_t i = 0; i < x.size(); ++i) {
        const Vec& p = x[i];
        out[i] = {origin[0] + r[0] * p[0] + r[1] * p[1] + r[2] * p[2],
                  origin[1] + r[3] * p[0] + r[4] * p[1] + r[5] * p[2],
                  origin[2] + r[6] * p[0] + r[7] * p[1] + r[8] * p[2]};
    }
}

ConformationPool sample_molecule(const ReferenceModel& model, double kappa_motif, const SamplerSettings& settings) {
    const std::size_t beads = model.shape.beads;
    rng::Pcg32 random(settings.seed, kSamplerStream);
    std::vector<Vec> x(beads);
    for (std::size_t i = 0; i < beads; ++i) {
        x[i] = {0.97 * static_cast<double>(i), 0.0, 0.0};
    }
    double energy = intramolecular_energy(model, x, kappa_motif);
    if (!std::isfinite(energy)) {
        throw std::runtime_error("the straight start of a reference molecule has no finite energy");
    }
    double step = 0.1;
    std::size_t tried = 0;
    std::size_t accepted = 0;
    const double beta = 1.0 / model.kt;
    const auto sweep = [&] {
        for (std::size_t move = 0; move < beads; ++move) {
            const auto bead = std::min(static_cast<std::size_t>(random.next_unit() * static_cast<double>(beads)),
                                       beads - 1);
            const Vec old = x[bead];
            for (double& coordinate : x[bead]) {
                coordinate += step * (2.0 * random.next_unit() - 1.0);
            }
            const double trial = intramolecular_energy(model, x, kappa_motif);
            ++tried;
            if (trial <= energy || random.next_unit() < std::exp(-beta * (trial - energy))) {
                energy = trial;
                ++accepted;
            } else {
                x[bead] = old;
            }
        }
    };

    // Burn-in, in rounds of 100 sweeps; each round rescales the step by its acceptance.
    for (std::size_t round = 0; round < std::max<std::size_t>(settings.burn_in_sweeps / 100, 1); ++round) {
        tried = accepted = 0;
        for (int s = 0; s < 100; ++s) {
            sweep();
        }
        const double acceptance = static_cast<double>(accepted) / static_cast<double>(tried);
        step *= std::clamp(acceptance / kTargetAcceptance, 0.5, 2.0);
    }

    ConformationPool pool(beads);
    std::vector<Vec> relative(beads);
    std::vector<Vec> turned(beads);
    for (std::size_t sample = 0; sample < settings.samples; ++sample) {
        for (std::size_t s = 0; s < settings.sweeps_between; ++s) {
            sweep();
        }
        const Vec& sticker = x[model.shape.sticker];
        for (std::size_t i = 0; i < beads; ++i) {
            relative[i] = {x[i][0] - sticker[0], x[i][1] - sticker[1], x[i][2] - sticker[2]};
        }
        place(relative, random_rotation(random), {0.0, 0.0, 0.0}, turned);
        pool.add(turned, motif_bend_shape(model, x));
    }
    return pool;
}

}  // namespace mnemo::validate

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "rng/pcg32.hpp"
#include "validate/reference_energy.hpp"

namespace mnemo::validate {

// Conformations of one isolated molecule, each with its sticker at the origin and a uniformly random
// orientation, with the motif's bending shape factor and the molecule's extent (the largest distance of a
// bead from the sticker).
class ConformationPool {
public:
    explicit ConformationPool(std::size_t beads = 0) : beads_(beads) {}

    void add(std::span<const Vec> x, double bend_shape);

    [[nodiscard]] std::size_t size() const noexcept { return shapes_.size(); }
    [[nodiscard]] std::size_t beads() const noexcept { return beads_; }
    [[nodiscard]] std::span<const Vec> operator[](std::size_t i) const noexcept {
        return {positions_.data() + i * beads_, beads_};
    }
    [[nodiscard]] double bend_shape(std::size_t i) const noexcept { return shapes_[i]; }
    [[nodiscard]] double extent(std::size_t i) const noexcept { return extents_[i]; }

private:
    std::size_t beads_;
    std::vector<Vec> positions_;
    std::vector<double> shapes_;
    std::vector<double> extents_;
};

struct SamplerSettings {
    std::size_t samples = 20000;
    std::size_t sweeps_between = 20;  // Metropolis sweeps (one move per bead) between kept conformations
    std::size_t burn_in_sweeps = 5000;
    std::uint64_t seed = 1;
};

// Metropolis Monte Carlo of one molecule in free space under intramolecular_energy with kappa_motif:
// single-bead moves uniform in a cube, whose edge is tuned towards 40 % acceptance during the burn-in and
// fixed afterwards. Starts from a straight chain with bonds of 0.97 sigma.
[[nodiscard]] ConformationPool sample_molecule(const ReferenceModel& model, double kappa_motif,
                                               const SamplerSettings& settings);

// A uniformly random rotation (Shoemake's random unit quaternion), as a row-major 3 x 3 matrix.
using Rotation = std::array<double, 9>;
[[nodiscard]] Rotation random_rotation(rng::Pcg32& random) noexcept;

// A point uniform in the ball of `radius` around the origin.
[[nodiscard]] Vec random_in_ball(rng::Pcg32& random, double radius) noexcept;

// out[i] = origin + rotation x[i].
void place(std::span<const Vec> x, const Rotation& rotation, const Vec& origin, std::span<Vec> out) noexcept;

}  // namespace mnemo::validate

#pragma once

#include <cstddef>
#include <cstdint>

#include "core/box.hpp"
#include "validate/reference_energy.hpp"
#include "validate/sampler.hpp"
#include "validate/statistics.hpp"

namespace mnemo::validate {

struct IntegralSettings {
    std::size_t batches = 64;
    std::size_t samples_per_batch = 200000;
    std::uint64_t seed = 1;
    std::size_t threads = 1;
};

// One molecule of a pair integral: its motif state, and the bending constant and sampler of its pools.
struct PoolSpec {
    std::uint8_t z = 0;
    double kappa = 0.0;
    SamplerSettings sampling{};
};

// Two molecules in a periodic box (test T4). Each unit is a batch of samples: column 0 holds its mean of
// exp(-(U_edge + U_wca) / kT) over sticker separations s uniform in the ball of radius R_link, column 1 its
// mean of exp(-U_wca / kT) over s uniform in the box, both molecules drawn from their pools with
// independent random rotations and every bead pair by the minimum image. Then
//   J2 = (4 pi / 3) R_link^3 x column 0,   V - B = V x column 1,   P(bound) / P(free) = J2 / (V - B)
// exactly in the box, for molecules small against half its edge. Every batch samples its own pools (one for
// both molecules when their specs sample alike), the seeds mixed with the batch index, so the batches are
// independent repeats and their spread carries the error of the pools too.
[[nodiscard]] UnitTable pair_integral_batches(const ReferenceModel& model, const PoolSpec& a, const PoolSpec& b,
                                              const core::Box& box, const IntegralSettings& settings);

// beta (F(kappa_o) - F(kappa_d)) of one isolated molecule, F = -kT ln of its configurational integral with
// the motif's bending constant kappa: the free energy part of a D -> O switch besides dg0. Bennett's
// acceptance ratio over `stages` + 1 constants evenly spaced in ln(kappa + 1). Each unit is one batch of
// independent Markov chains (one per constant); its columns hold the batch's estimate for each gap, so the
// sum of the column means is the estimate.
[[nodiscard]] UnitTable switch_free_energy_batches(const ReferenceModel& model, double kappa_d, double kappa_o,
                                                   std::size_t stages, const SamplerSettings& per_stage,
                                                   std::size_t batches, std::size_t threads);

// Bennett's acceptance ratio for equal sample counts: the root d of
//   sum_i 1 / (1 + exp(w_forward_i - d)) = sum_j 1 / (1 + exp(w_reverse_j + d)),
// with w the reduced work from each end state to the other. d = beta (F_1 - F_0).
[[nodiscard]] double bennett(const std::vector<double>& w_forward, const std::vector<double>& w_reverse);

}  // namespace mnemo::validate

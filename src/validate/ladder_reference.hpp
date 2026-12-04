#pragma once

#include <cstddef>
#include <cstdint>

#include "validate/reference_energy.hpp"
#include "validate/sampler.hpp"
#include "validate/statistics.hpp"

namespace mnemo::validate {

struct LadderSettings {
    std::size_t max_length = 8;
    std::size_t trials = 256;  // Rosenbluth trials per added molecule
    std::size_t chains_per_batch = 2000;
    std::size_t batches = 64;
    std::uint64_t seed = 1;
    std::size_t threads = 1;
};

// Columns of a ladder batch table.
struct LadderLayout {
    std::size_t max_length = 8;

    [[nodiscard]] std::size_t path(std::size_t n) const noexcept { return n - 1; }            // n = 1 .. max
    [[nodiscard]] std::size_t ring(std::size_t n) const noexcept { return max_length + n - 1; }  // n = 3 .. max
    // Interior vertices of open ladders of 3 (k = 0) or 4 (k = 1) motifs: their weight, weight x
    // straightness and weight x [straightness > 0.5].
    [[nodiscard]] std::size_t vertices(std::size_t k) const noexcept { return 2 * max_length + 3 * k; }
    [[nodiscard]] std::size_t straight_sum(std::size_t k) const noexcept { return vertices(k) + 1; }
    [[nodiscard]] std::size_t straight_count(std::size_t k) const noexcept { return vertices(k) + 2; }
    [[nodiscard]] std::size_t columns() const noexcept { return 2 * max_length + 6; }
};

// Cluster integrals of ladders of O motifs (tests T5, T6), each molecule carrying one motif:
//   J_n = integral over the positions and orientations of molecules 2..n relative to molecule 1, and over
//         their conformations, of exp(-H / kT) of the open ladder 1-2-...-n (its n - 1 edges, U_3 at its
//         n - 2 inner motifs, WCA between every pair of molecules), in units of the free molecules;
//   J_n^ring the same for the ring of n motifs (n edges, U_3 at every motif).
// With these, an ideal mixture of ladders obeys c_n = (J_n / 2) c_1^n for n >= 2 (n! / 2 labelled paths
// over n! permutations) and c_n^ring = (J_n^ring / 2n) c_1^n ((n - 1)! / 2 labelled cycles).
// Estimated by Rosenbluth chain growth in free space: each added molecule gets `trials` candidates with its
// sticker uniform in the ball of R_link around the last sticker, a conformation from the batch's pool and a
// random rotation; one is kept with probability proportional to its Boltzmann weight, and the chain's weight
// gathers the ball volume times the trials' mean weight, which makes it an unbiased estimate of J_n at every
// length. The ring weight closes each open chain of n >= 3. Each unit is one batch of chains (LadderLayout
// gives the columns, means over its chains). Every batch samples its own pool of conformations with
// `sampling` (its seed mixed with the batch index) at the motif's bending constant, so the batches are
// independent repeats of the whole estimate and their spread carries the error of the pools too.
[[nodiscard]] UnitTable ladder_integral_batches(const ReferenceModel& model, double kappa_motif,
                                                const SamplerSettings& sampling, const LadderSettings& settings);

}  // namespace mnemo::validate

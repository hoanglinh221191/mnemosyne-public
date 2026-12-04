#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "cli/options.hpp"
#include "core/box.hpp"
#include "model/topology.hpp"
#include "validate/reference_energy.hpp"

namespace mnemo::validate {

// The molecule of tests T4-T6: one motif of 4 beads and nothing else, so the motif and its sticker (the
// third bead) are those of the production chains.
inline constexpr model::ChainSpec kMolecule{4, 1, 4};

// -validate-seed K moves every seed of a validation, those of the runs and those of the reference pools and
// batches, by kSeedStride K. The base seeds lie below kSeedStride, so two values of K never share a seed, and
// K = 0 keeps the seeds of the first versions.
inline constexpr std::uint64_t kSeedStride = 1000000;

// A set of replicas of one run: replica k (0-based) runs in <out>/runs/<name>/r<k> with seed
// seed_base + seed_offset + k. seed_offset (kSeedStride K) also moves the seeds of the set's references.
struct RunSet {
    std::string name;
    cli::Options options;  // command, out_dir and seed are set per replica
    std::size_t replicas = 4;
    std::uint64_t burn_in = 0;  // steps left out of every statistic
    std::uint64_t seed_base = 1;
    std::uint64_t seed_offset = 0;
};

// A T4 case: two molecules, the sticker parameters of the case, motif states fixed unless `switching`.
struct PairCase {
    std::string name;
    std::string label;
    RunSet runs;
    bool switching = false;
    std::uint8_t z = 0;  // both motifs, when they do not switch
};

// One density of a ladder test (T5 or T6), every motif O.
struct LadderCase {
    std::string name;
    double concentration = 0.0;  // molecules per sigma^3
    RunSet runs;
};

struct LadderTest {
    std::string name;   // t5 or t6
    std::string title;
    std::vector<LadderCase> densities;
};

// The dense test of the time step: replicas of a sticker-free melt from the lattice start, each continued
// with stickers on (the quench) at dt and at dt / 2 from the same checkpoint. Replica r has the seed
// seed_base + seed_offset + r in all three runs.
struct StepTest {
    cli::Options melt;    // stickers off
    cli::Options branch;  // stickers on; dt, steps and stream intervals are set per branch
    std::size_t replicas = 16;
    double melt_time = 300.0;    // tau0
    double branch_time = 200.0;  // tau0
    double dt = 0.005;           // and dt / 2
    std::uint64_t seed_base = 4000;
    std::uint64_t seed_offset = 0;
};

// Run lengths are multiplied by `scale` (1 for the full tests; small values for a quick check of the
// machinery, which then cannot pass on statistics). Every run of T4-T6, and so every reference Hamiltonian,
// carries `attraction`, the non-specific attraction of the model under test (lambda = 0 for model v02); their
// other parameters are the tests' own, chosen for the regime each test needs.
[[nodiscard]] std::vector<PairCase> pair_cases(double scale, const forces::AttractionParams& attraction);
[[nodiscard]] LadderTest ordered_ladder_test(double scale, const forces::AttractionParams& attraction);  // T5
[[nodiscard]] LadderTest control_ladder_test(double scale, const forces::AttractionParams& attraction);  // T6

// The time-step test runs the model under test: `model` (the options of the command line) gives the system,
// the force field with its attraction, the stickers, the thermostat, the time step dt and -simd. The test sets
// only its protocol: the lattice start, the sticker-free melt, the quench, the lengths, the output intervals,
// the seeds and the output directories.
[[nodiscard]] StepTest step_test(double scale, const cli::Options& model);

// The reference Hamiltonian and box of a run's options.
[[nodiscard]] ReferenceModel reference_model(const cli::Options& options);
[[nodiscard]] core::Box run_box(const cli::Options& options);

}  // namespace mnemo::validate

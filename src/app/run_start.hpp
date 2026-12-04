#pragma once

#include <cstddef>
#include <cstdint>
#include <string_view>

#include "cli/options.hpp"
#include "core/box.hpp"
#include "core/state.hpp"
#include "md/strain.hpp"
#include "model/topology.hpp"
#include "stickers/graph.hpp"

namespace mnemo::app {

// The box of a run of `beads` beads: volume beads / -density, a square cross-section and Lz = -box-ratio Lx,
//   Lx = Ly = cbrt(beads / (density ratio)),   Lz = ratio Lx.
// Ratio 1 gives the cube of edge cbrt(beads / density), the box of every run before the option existed.
[[nodiscard]] core::Box run_box(std::size_t beads, const cli::SystemOptions& system);

// -from and -continue take the box from a checkpoint, and go on only in the box the options give: throws
// std::runtime_error naming `source` when an edge of `box` differs from run_box() by more than 1e-12 of it.
// (The lattice start's edge, n cbrt(1 / density), differs from cbrt(N / density) only by rounding.) A run with a
// step strain continues in run_box() strained by it; -from always starts from the unstrained box.
void require_run_box(const core::Box& box, std::size_t beads, const cli::SystemOptions& system,
                     std::string_view source, const md::StepStrain& strain = {});

// The longest FENE bond and sticker tether of a state (minimum image), with where they are.
struct LongestBonds {
    double fene = 0.0;
    std::size_t fene_bead = 0;  // the bond joins this bead and the next
    double tether = 0.0;        // 0 without an edge
    std::uint32_t tether_a = 0;
    std::uint32_t tether_b = 0;
};
[[nodiscard]] LongestBonds longest_bonds(const model::Topology& topology, const core::State& state,
                                         const stickers::StickerGraph* graph);

// A step strain must leave every FENE bond shorter than its R0 and every sticker tether shorter than R_link, where
// their energies diverge. Throws std::runtime_error naming the bond otherwise; the run does not start (the pair of
// branches is then left out, docs/analysis.md "Step strain").
void require_strained_bonds_fit(const LongestBonds& bonds, double fene_r0, double link_r0, bool stickers);

// The beads of a new run, placed by -start. The lattice and gas starts fill a cube, so they refuse a
// -box-ratio other than 1; the slab start fills run_box() with a block at -slab-density.
[[nodiscard]] core::State start_state(const model::Topology& topology, const cli::SystemOptions& system,
                                      std::uint64_t seed);

}  // namespace mnemo::app

#pragma once

#include <cstdint>

#include "core/state.hpp"
#include "model/topology.hpp"

namespace mnemo::model {

// Places the chains of `topology` at random in a cubic box of bead number density `density`, each grown
// as a self-avoiding random walk:
//   - bonds of 0.97 sigma, about the FENE + WCA minimum;
//   - no bond turning back by more than about 107 degrees;
//   - no two beads closer than 0.9 sigma (minimum image) unless bonded.
// It makes the dilute systems the lattice start cannot (its spacing would stretch every bond past R0),
// for any bead count, and with no alignment to melt away. Positions are unwrapped, so a chain may cross
// the box edge. Velocities and forces are zero. Throws std::runtime_error when a chain finds no room: the
// density is then too high for random placement, and the lattice start is the one to use.
[[nodiscard]] core::State make_gas_state(const Topology& topology, double density, std::uint64_t seed);

}  // namespace mnemo::model

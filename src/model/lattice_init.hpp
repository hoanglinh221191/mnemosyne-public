#pragma once

#include <cstdint>

#include "core/state.hpp"
#include "model/topology.hpp"

namespace mnemo::model {

// Places the beads of `topology` on a simple cubic lattice of number density `density` (n^3 beads
// needed). The lattice is filled along a path that steps to a neighbouring site every time (rows
// alternate direction, layers alternate order), so consecutive beads, and therefore every bond,
// start one lattice spacing apart. Each bead then moves by a uniform random offset in
// [-jitter, jitter] per axis; jitter must stay below a quarter of the spacing. Velocities and forces
// are zero.
[[nodiscard]] core::State make_lattice_state(const Topology& topology, double density, double jitter,
                                             std::uint64_t seed);

}  // namespace mnemo::model

#pragma once

#include <cstdint>

#include "core/box.hpp"
#include "core/state.hpp"
#include "model/topology.hpp"

namespace mnemo::model {

// Places the beads of `topology` in `box` as a dense block that fills the whole x-y cross-section and sits
// in the middle of the z edge, with the rest of the box empty: the start of a slab (direct coexistence)
// run, whose dilute phase then forms by evaporation.
//   - The block is a lattice of nx x ny sites per layer, nx = round(lx / a) and ny = round(ly / a) with
//     a = cbrt(1 / block_density), so that its rows tile the periodic cross-section exactly (spacings
//     lx / nx and ly / ny); its layers lie 1 / (block_density ax ay) apart, so every full layer holds
//     exactly the block density.
//   - The beads fill it along the path of the lattice start (rows alternate direction, layers alternate
//     order), so consecutive beads, and therefore every bond, start one spacing apart.
//   - When the bead count is not a multiple of nx ny, the last layer is filled only in part: the path stops
//     inside it, after whole rows and part of one more.
//   - The layers are centred on lz / 2.
// Each bead then moves by a uniform random offset in [-jitter, jitter] per axis; jitter must stay below a
// quarter of the smallest spacing. Velocities and forces are zero. Throws std::invalid_argument when the
// block is thicker than the box: the block density must be at least the bead density of the whole box.
[[nodiscard]] core::State make_slab_state(const Topology& topology, const core::Box& box, double block_density,
                                          double jitter, std::uint64_t seed);

// The start of a droplet: the beads as a ball in the middle of `box`, with the rest of the box empty.
//   - Every chain fills one cell of s x s x l lattice sites, s the smallest number with s^3 sites for the
//     longest chain and l the smallest number of layers of s x s that hold it (4 x 4 x 2 for 32 beads), along
//     the path of the slab start, so that every bond starts one spacing apart. The sites lie
//     a = cbrt(n / (s s l block_density)) apart in every direction, n the longest chain: a full cell holds the
//     block density.
//   - The cells tile space with a corner on the centre of the box. The chains take the cells whose centres
//     are nearest to it; cells at the same distance are taken in an order drawn from the seed, so that
//     different seeds leave different steps on the surface. The chains are numbered from the bottom cell up.
// Each bead then moves by a uniform random offset in [-jitter, jitter] per axis; jitter must stay below a
// quarter of the spacing. Velocities and forces are zero. Throws std::invalid_argument when the ball does not
// fit into the box.
[[nodiscard]] core::State make_drop_state(const Topology& topology, const core::Box& box, double block_density,
                                          double jitter, std::uint64_t seed);

}  // namespace mnemo::model

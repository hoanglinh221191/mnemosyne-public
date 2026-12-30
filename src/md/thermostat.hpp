#pragma once

#include <cstdint>

#include "core/state.hpp"
#include "forces/neighbor_list.hpp"
#include "md/params.hpp"
#include "stress/tensor.hpp"

namespace mnemo::md {

// DPD O step over one time step by Shardlow's sequential pair update. For every listed pair i < j closer
// than params.dpd_cutoff, in list order, the relative velocity along the pair axis,
// u = e_ij . (v_i - v_j) with e_ij = (r_i - r_j) / r, is replaced by the exact Ornstein-Uhlenbeck solution
//   u' = u exp(-lambda dt) + sqrt(kT / mu * (1 - exp(-2 lambda dt))) xi,   lambda = gamma w_D(r) / mu,
// where mu = m / 2 is the reduced mass; the impulse mu (u' - u) e_ij goes to i and its opposite to j.
// Every update keeps the pair's momentum and the Maxwell-Boltzmann distribution exactly, and leaves the
// positions alone. xi comes from Philox counter (step, i, j). The list must cover the cutoff.
// Unless impulse_virial is null, every update adds r_ij (x) dp_i to it, dp_i = m dv_i the impulse it gave i
// (the DPD part of the momentum flux; docs/stress.md). Returns the change of kinetic energy.
[[nodiscard]] double dpd_sweep(core::State& state, const forces::NeighborList& list, const IntegratorParams& params,
                               std::uint64_t seed, std::uint64_t step,
                               stress::Tensor* impulse_virial = nullptr) noexcept;

// Langevin O step: v <- c v + sqrt((1 - c^2) kT / m) xi with c = exp(-gamma dt), per bead and component,
// with xi from Philox counter (step, bead). It does not conserve momentum. Returns the change of kinetic
// energy.
[[nodiscard]] double langevin_step(core::State& state, const IntegratorParams& params, std::uint64_t seed,
                                   std::uint64_t step) noexcept;

// The centre plane of a slab normal to z: the circular mean c of every bead's z on the period
// lz, then c + the mean of the offsets z - c wrapped into [-lz/2, lz/2). The same rule as the depth analyses. One
// serial pass in bead order, so the result does not depend on the thread count.
[[nodiscard]] double slab_centre_z(const core::State& state) noexcept;

// Zone friction (IntegratorParams::zone_gamma): the Langevin O step of rate zone_gamma on the
// beads of the chosen zone only, with xi from Philox counter (step, bead) on its own stream, so the other streams and
// the beads outside the zone are untouched. The zone uses the centre plane of the positions at this point of the
// step. Returns the change of kinetic energy; does nothing when zone_gamma is 0.
[[nodiscard]] double zone_langevin_step(core::State& state, const IntegratorParams& params, std::uint64_t seed,
                                        std::uint64_t step) noexcept;

}  // namespace mnemo::md

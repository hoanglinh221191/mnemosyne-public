#pragma once

#include <cstdint>
#include <span>

#include "core/state.hpp"
#include "exec/executor.hpp"
#include "forces/neighbor_list.hpp"
#include "forces/params.hpp"
#include "model/topology.hpp"
#include "stress/tensor.hpp"

namespace mnemo::stress {

// The configurational virial W = sum_i r_i (x) F_i of each backbone term, each written through the separations
// it depends on: W = -sum over separations s of s (x) dU/ds. For a pair that is r_ij (x) f_ij, with
// r_ij = r_i - r_j and f_ij the force on i.
struct BackboneVirial {
    Tensor wca;
    Tensor fene;
    Tensor bend;
};

// The backbone virial at the state's positions. `list` must cover the WCA cutoff at these positions: the
// force field's list right after an evaluation at them. The WCA pairs are summed once each by a scalar pass,
// whichever kernel computes the forces. Work is split into fixed blocks of whole chains, block sums added in
// block order, so the result does not depend on the executor's size. A FENE bond at or beyond R0 (an error
// for the force field) adds nothing.
[[nodiscard]] BackboneVirial backbone_virial(const model::Topology& topology, const forces::ForceFieldParams& params,
                                             const forces::NeighborList& list, const core::State& state,
                                             std::span<const std::uint8_t> motif_state, exec::Executor& executor);

}  // namespace mnemo::stress

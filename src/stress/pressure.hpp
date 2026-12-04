#pragma once

#include <cstdint>

#include "core/state.hpp"
#include "exec/executor.hpp"
#include "forces/force_field.hpp"
#include "model/topology.hpp"
#include "stickers/graph.hpp"
#include "stickers/model.hpp"
#include "stress/tensor.hpp"

namespace mnemo::stress {

// The pressure tensor P = -sigma (the momentum flux, positive in compression; sigma is the Cauchy stress,
// positive in tension) by part, each an energy per volume (docs/stress.md):
//   kinetic                    sum_i m v_i (x) v_i / V, with the state's full-step velocities
//   wca, fene, bend, sticker   W / V of each term at the state's positions, graph and motif states
//   dpd                        the DPD impulses sum r_ij (x) dp_ij of the last dpd_steps steps / (V dpd_steps dt)
struct PressureParts {
    Tensor kinetic;
    Tensor wca;
    Tensor fene;
    Tensor bend;
    Tensor sticker;
    Tensor dpd;
    std::uint64_t dpd_steps = 0;  // with none the DPD part is zero

    // The sum of the parts, added in the order above.
    [[nodiscard]] Tensor total() const noexcept;
};

// sum_i m v_i (x) v_i. These velocities are the peculiar ones, since nothing imposes a flow: the streaming
// velocity is zero (DPD and plain dynamics keep the total momentum at zero, the Langevin background is at rest).
[[nodiscard]] Tensor kinetic_tensor(const core::State& state, double mass) noexcept;

// The parts at the current state, which must be right after a step or prime(): positions have not moved since
// the force field's last evaluation, so its neighbour list covers them. `stickers` is null without a sticker
// layer; `impulses` holds the DPD impulses since the last measurement.
[[nodiscard]] PressureParts measure_pressure(const model::Topology& topology, const forces::ForceField& field,
                                             const stickers::StickerModel* stickers, const core::State& state,
                                             const stickers::StickerState& sticker_state, double mass, double dt,
                                             const ImpulseSum& impulses, exec::Executor& executor);

}  // namespace mnemo::stress

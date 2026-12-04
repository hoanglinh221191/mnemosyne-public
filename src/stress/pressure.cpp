#include "stress/pressure.hpp"

#include "stress/backbone.hpp"

namespace mnemo::stress {

Tensor PressureParts::total() const noexcept {
    Tensor sum = kinetic;
    sum += wca;
    sum += fene;
    sum += bend;
    sum += sticker;
    sum += dpd;
    return sum;
}

Tensor kinetic_tensor(const core::State& state, double mass) noexcept {
    Tensor sum;
    for (std::size_t i = 0; i < state.size(); ++i) {
        add_outer(sum, state.vx[i], state.vy[i], state.vz[i], state.vx[i], state.vy[i], state.vz[i]);
    }
    return scaled(sum, mass);
}

PressureParts measure_pressure(const model::Topology& topology, const forces::ForceField& field,
                               const stickers::StickerModel* stickers, const core::State& state,
                               const stickers::StickerState& sticker_state, double mass, double dt,
                               const ImpulseSum& impulses, exec::Executor& executor) {
    const double inverse_volume = 1.0 / state.box.volume();
    const BackboneVirial backbone =
        backbone_virial(topology, field.params(), field.neighbor_list(), state, sticker_state.z, executor);
    PressureParts parts;
    parts.kinetic = scaled(kinetic_tensor(state, mass), inverse_volume);
    parts.wca = scaled(backbone.wca, inverse_volume);
    parts.fene = scaled(backbone.fene, inverse_volume);
    parts.bend = scaled(backbone.bend, inverse_volume);
    if (stickers != nullptr) {
        parts.sticker = scaled(stickers->virial(state, sticker_state), inverse_volume);
    }
    parts.dpd_steps = impulses.steps;
    if (impulses.steps > 0) {
        parts.dpd = scaled(impulses.virial, inverse_volume / (static_cast<double>(impulses.steps) * dt));
    }
    return parts;
}

}  // namespace mnemo::stress

#pragma once

#include <cstdint>
#include <span>

#include "core/state.hpp"
#include "exec/executor.hpp"
#include "forces/force_field.hpp"
#include "md/params.hpp"
#include "stickers/graph.hpp"
#include "stickers/model.hpp"
#include "stickers/reactions.hpp"
#include "stickers/terms.hpp"
#include "stress/tensor.hpp"

namespace mnemo::md {

// BAOAB splitting with a reaction step at the end: B (half kick), A (half drift), O (thermostat over the
// whole step at fixed positions), A (half drift), F (forces), B (half kick), J (sticker reactions at fixed
// positions and momenta). When J changes the graph or motif states, the forces become those of the new
// ones at the same positions (only bending and the sticker terms depend on them), for the next step's
// first half kick. J thus sits between the two half kicks that meet at a step boundary, which keeps the
// splitting symmetric: run before F, it would give the whole kick around an event to the new forces, an
// impulse of (dt / 2m)(F_new - F_old) on the reacting beads, and the conserved energy would random-walk
// by (dt / 2) v.(F_new - F_old) per event. Without a sticker model J is skipped, and with
// Thermostat::kNone as well the step is velocity Verlet. Random numbers come from Philox counters tied to
// (step, bead or motif, ...), so a trajectory does not depend on the thread count.
class Integrator {
public:
    // The field, and the sticker model when given, must outlive the integrator. For the DPD thermostat the
    // field's neighbour list has to cover params.dpd_cutoff (pass that as minimum_list_cutoff).
    Integrator(forces::ForceField& field, const IntegratorParams& params, std::uint64_t seed,
               stickers::StickerModel* stickers = nullptr);

    // Forces at the current positions; call before the first step and whenever positions, the graph or the
    // motif states were set from outside. Returns the energy terms.
    forces::EnergyTerms prime(core::State& state, stickers::StickerState& sticker_state, exec::Executor& executor);

    // One step; returns the energy terms at the new positions. Throws std::logic_error before prime().
    forces::EnergyTerms step(core::State& state, stickers::StickerState& sticker_state, exec::Executor& executor);

    // The same without a sticker model: the motif states stay as given.
    forces::EnergyTerms prime(core::State& state, std::span<const std::uint8_t> motif_state,
                              exec::Executor& executor);
    forces::EnergyTerms step(core::State& state, std::span<const std::uint8_t> motif_state,
                             exec::Executor& executor);

    [[nodiscard]] std::uint64_t steps_done() const noexcept { return step_; }

    // Energy handed to the bath so far: the kinetic energy the O steps removed, and the dH of every
    // accepted reaction (jumps at fixed momenta are isothermal). E_kin + U + bath_energy() stays constant
    // up to the splitting error (GROMACS calls the sum "conserved energy").
    [[nodiscard]] double bath_energy() const noexcept { return bath_energy_; }
    [[nodiscard]] double reaction_energy() const noexcept { return reaction_energy_; }
    [[nodiscard]] const stickers::ReactionCounts& reaction_counts() const noexcept { return reaction_counts_; }
    // Sticker terms at the last force evaluation (all zero without a sticker model).
    [[nodiscard]] const stickers::StickerEnergy& sticker_energy() const noexcept { return sticker_energy_; }

    [[nodiscard]] const IntegratorParams& params() const noexcept { return params_; }

    // While set, every accepted reaction is appended to *log in the order applied (nullptr stops it).
    void set_event_log(std::vector<stickers::ReactionEvent>* log) noexcept { event_log_ = log; }

    // While set, every step adds the virial of its DPD pair impulses to sum->virial (nothing for the other
    // thermostats) and counts itself in sum->steps (nullptr stops it).
    void set_impulse_sum(stress::ImpulseSum* sum) noexcept { impulse_sum_ = sum; }

    // The counters of a run that goes on from a checkpoint: steps done (the Philox counters continue from
    // there), energy handed to the bath, summed dH of the reactions, reaction counts. Call prime() after.
    void restore(std::uint64_t steps_done, double bath_energy, double reaction_energy,
                 const stickers::ReactionCounts& counts) noexcept {
        step_ = steps_done;
        bath_energy_ = bath_energy;
        reaction_energy_ = reaction_energy;
        reaction_counts_ = counts;
    }

private:
    forces::EnergyTerms evaluate(core::State& state, std::span<const std::uint8_t> motif_state,
                                 const stickers::StickerState* sticker_state, exec::Executor& executor);
    forces::EnergyTerms advance(core::State& state, std::span<const std::uint8_t> motif_state,
                                stickers::StickerState* sticker_state, exec::Executor& executor);
    // J, then the forces and energy terms of the new graph and motif states if it changed any.
    forces::EnergyTerms run_reactions(core::State& state, std::span<const std::uint8_t> motif_state,
                                      stickers::StickerState& sticker_state, forces::EnergyTerms energy,
                                      exec::Executor& executor);

    forces::ForceField& field_;
    stickers::StickerModel* stickers_;
    IntegratorParams params_;
    std::uint64_t seed_;
    std::uint64_t step_ = 0;
    double bath_energy_ = 0.0;
    double reaction_energy_ = 0.0;
    stickers::ReactionCounts reaction_counts_{};
    stickers::StickerEnergy sticker_energy_{};
    std::vector<stickers::ReactionEvent>* event_log_ = nullptr;
    stress::ImpulseSum* impulse_sum_ = nullptr;
    bool primed_ = false;
};

}  // namespace mnemo::md

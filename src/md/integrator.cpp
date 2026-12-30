#include "md/integrator.hpp"

#include <stdexcept>

#include "md/thermostat.hpp"

namespace mnemo::md {
namespace {

void kick(core::State& state, double dt_over_mass, exec::Executor& executor) {
    executor.for_blocks(state.size(), executor.size(), [&](std::size_t begin, std::size_t end, std::size_t) {
        for (std::size_t i = begin; i < end; ++i) {
            state.vx[i] += dt_over_mass * state.fx[i];
            state.vy[i] += dt_over_mass * state.fy[i];
            state.vz[i] += dt_over_mass * state.fz[i];
        }
    });
}

void drift(core::State& state, double dt, exec::Executor& executor) {
    executor.for_blocks(state.size(), executor.size(), [&](std::size_t begin, std::size_t end, std::size_t) {
        for (std::size_t i = begin; i < end; ++i) {
            state.x[i] += dt * state.vx[i];
            state.y[i] += dt * state.vy[i];
            state.z[i] += dt * state.vz[i];
        }
    });
}

void require_no_sticker_model(const stickers::StickerModel* model) {
    if (model != nullptr) {
        throw std::logic_error("this integrator has a sticker model: pass its StickerState");
    }
}

}  // namespace

Integrator::Integrator(forces::ForceField& field, const IntegratorParams& params, std::uint64_t seed,
                       stickers::StickerModel* stickers)
    : field_(field), stickers_(stickers), params_(params), seed_(seed) {
    validate(params_);
    if (params_.thermostat == Thermostat::kDpd && field_.neighbor_list().cutoff() < params_.dpd_cutoff) {
        throw std::invalid_argument("the force field's neighbour list does not cover the DPD cutoff");
    }
}

forces::EnergyTerms Integrator::prime(core::State& state, stickers::StickerState& sticker_state,
                                      exec::Executor& executor) {
    const forces::EnergyTerms energy = evaluate(state, sticker_state.z, &sticker_state, executor);
    primed_ = true;
    return energy;
}

forces::EnergyTerms Integrator::step(core::State& state, stickers::StickerState& sticker_state,
                                     exec::Executor& executor) {
    return advance(state, sticker_state.z, &sticker_state, executor);
}

forces::EnergyTerms Integrator::prime(core::State& state, std::span<const std::uint8_t> motif_state,
                                      exec::Executor& executor) {
    require_no_sticker_model(stickers_);
    const forces::EnergyTerms energy = evaluate(state, motif_state, nullptr, executor);
    primed_ = true;
    return energy;
}

forces::EnergyTerms Integrator::step(core::State& state, std::span<const std::uint8_t> motif_state,
                                     exec::Executor& executor) {
    require_no_sticker_model(stickers_);
    return advance(state, motif_state, nullptr, executor);
}

forces::EnergyTerms Integrator::evaluate(core::State& state, std::span<const std::uint8_t> motif_state,
                                         const stickers::StickerState* sticker_state, exec::Executor& executor) {
    forces::EnergyTerms energy = field_.compute(state, motif_state, executor);
    if (stickers_ != nullptr && sticker_state != nullptr) {
        sticker_energy_ = stickers_->add_forces(state, *sticker_state);
        energy.sticker = sticker_energy_.total();
    }
    return energy;
}

forces::EnergyTerms Integrator::advance(core::State& state, std::span<const std::uint8_t> motif_state,
                                        stickers::StickerState* sticker_state, exec::Executor& executor) {
    if (!primed_) {
        throw std::logic_error("Integrator::prime() must run before the first step");
    }
    const double half_dt = 0.5 * params_.dt;
    const double half_dt_over_mass = half_dt / params_.mass;

    kick(state, half_dt_over_mass, executor);
    drift(state, half_dt, executor);
    switch (params_.thermostat) {
    case Thermostat::kDpd:
        field_.refresh_neighbor_list(state);
        bath_energy_ -= dpd_sweep(state, field_.neighbor_list(), params_, seed_, step_,
                                  impulse_sum_ != nullptr ? &impulse_sum_->virial : nullptr);
        break;
    case Thermostat::kLangevin:
        bath_energy_ -= langevin_step(state, params_, seed_, step_);
        break;
    case Thermostat::kNone:
        break;
    }
    if (params_.zone_gamma > 0.0) {
        // Zone friction: skipped entirely at its default, so runs without it are unchanged.
        bath_energy_ -= zone_langevin_step(state, params_, seed_, step_);
    }
    drift(state, half_dt, executor);
    forces::EnergyTerms energy = evaluate(state, motif_state, sticker_state, executor);
    kick(state, half_dt_over_mass, executor);
    if (stickers_ != nullptr && sticker_state != nullptr) {
        energy = run_reactions(state, motif_state, *sticker_state, energy, executor);
    }
    if (impulse_sum_ != nullptr) {
        ++impulse_sum_->steps;
    }
    ++step_;
    return energy;
}

forces::EnergyTerms Integrator::run_reactions(core::State& state, std::span<const std::uint8_t> motif_state,
                                              stickers::StickerState& sticker_state, forces::EnergyTerms energy,
                                              exec::Executor& executor) {
    const stickers::ReactionCounts before = reaction_counts_;
    const double delta =
        stickers_->react(state, sticker_state, params_.dt, params_.kt, seed_, step_, reaction_counts_, event_log_);
    reaction_energy_ += delta;
    bath_energy_ -= delta;
    const bool switched = reaction_counts_.to_o != before.to_o || reaction_counts_.to_d != before.to_d;
    const bool relinked = reaction_counts_.links != before.links || reaction_counts_.unlinks != before.unlinks;
    if (!switched && !relinked) {
        return energy;
    }
    // motif_state views sticker_state.z, so it already holds the new states.
    energy = field_.reset_forces(state, motif_state, switched, executor);
    sticker_energy_ = stickers_->add_forces(state, sticker_state);
    energy.sticker = sticker_energy_.total();
    return energy;
}

}  // namespace mnemo::md

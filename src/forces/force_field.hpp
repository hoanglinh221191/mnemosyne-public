#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "core/state.hpp"
#include "exec/executor.hpp"
#include "forces/fene.hpp"
#include "forces/neighbor_list.hpp"
#include "forces/params.hpp"
#include "forces/wca.hpp"
#include "model/topology.hpp"
#include "simd/isa.hpp"

namespace mnemo::forces {

struct EnergyTerms {
    double wca = 0.0;  // every non-bonded pair: WCA, and the attraction when it is on
    double fene = 0.0;
    double bend = 0.0;
    double sticker = 0.0;  // the sticker layer's total, filled in by the integrator

    [[nodiscard]] double total() const noexcept { return wca + fene + bend + sticker; }
};

// Throws std::invalid_argument naming the first parameter out of range.
void validate(const ForceFieldParams& params);

// Conservative forces of the bead-spring backbone: WCA between all beads (with the attraction when it is
// on), FENE bonds and bending. The sticker layer comes on top of it later.
class ForceField {
public:
    // The neighbour list covers the non-bonded cutoff (WCA, or r_c with the attraction), or
    // minimum_list_cutoff when that is larger (the range of a pair thermostat sharing the list). Throws
    // std::invalid_argument for bad parameters, an empty topology or an ISA the CPU lacks.
    ForceField(const model::Topology& topology, const ForceFieldParams& params, simd::Isa isa,
               double minimum_list_cutoff = 0.0);

    // Rebuilds the neighbour list when needed, stores every bead's force in state.fx/fy/fz and returns
    // the energy terms. Work is split into fixed blocks of whole chains, so forces and energies are
    // the same for any executor size. motif_state holds one entry per motif (0 = D, otherwise O).
    // Throws std::domain_error when a force or an energy term is not finite (overlapping beads, or a
    // step that blew up) and when a FENE bond reaches R0.
    EnergyTerms compute(core::State& state, std::span<const std::uint8_t> motif_state, exec::Executor& executor);

    // Puts the backbone forces of the last compute() back into state.fx/fy/fz, dropping whatever was added
    // on top since (the sticker forces), with bending recomputed for new motif states when
    // motif_states_changed. Positions must not have moved since that compute(). Forces and energy terms
    // are then those compute() gives at these positions and motif states, bit for bit, without the WCA
    // and FENE work; the integrator calls this after the reaction step.
    EnergyTerms reset_forces(core::State& state, std::span<const std::uint8_t> motif_state,
                             bool motif_states_changed, exec::Executor& executor);

    // Rebuilds the neighbour list if `state` has moved too far from the last build.
    void refresh_neighbor_list(const core::State& state);

    // Builds the neighbour list from the box and positions of an earlier build (a checkpoint's), so that it
    // holds the same pairs in the same order and is rebuilt on the same steps as it would have been.
    void restore_neighbor_list(const core::State& reference) { neighbors_.build(reference); }

    [[nodiscard]] const NeighborList& neighbor_list() const noexcept { return neighbors_; }
    [[nodiscard]] const ForceFieldParams& params() const noexcept { return params_; }
    [[nodiscard]] simd::Isa isa() const noexcept { return isa_; }

    static constexpr std::uint32_t kNoBead = 0xFFFFFFFFU;

private:
    static constexpr std::size_t kMaxBlocks = 64;

    struct ForceCopy {
        std::vector<double> x, y, z;
    };

    const model::Topology& topology_;
    ForceFieldParams params_;
    simd::Isa isa_;
    WcaKernel wca_kernel_;
    NeighborList neighbors_;
    std::size_t blocks_;
    std::vector<EnergyTerms> block_energy_;
    std::vector<FeneOverstretch> block_overstretch_;
    std::vector<std::uint32_t> block_bad_bead_;  // first bead with a non-finite force, or kNoBead
    ForceCopy wca_fene_forces_;                  // of the last compute()
    ForceCopy backbone_forces_;                  // the same with bending
    EnergyTerms last_energy_{};
};

}  // namespace mnemo::forces

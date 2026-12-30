#pragma once

#include <cstdint>
#include <vector>

#include "core/state.hpp"
#include "forces/neighbor_list.hpp"
#include "forces/params.hpp"
#include "model/topology.hpp"
#include "stickers/graph.hpp"
#include "stickers/params.hpp"
#include "stickers/reactions.hpp"
#include "stickers/terms.hpp"

namespace mnemo::stickers {

// The sticker layer on top of the backbone force field: its energy and forces at fixed graph and motif
// states, and the reaction step J that changes them at fixed positions.
class StickerModel {
public:
    // The topology must outlive the model. bend is the backbone's, needed for the bending part of a
    // D <-> O switch. Throws std::invalid_argument for bad parameters.
    StickerModel(const model::Topology& topology, const StickerParams& params, const forces::BendParams& bend);

    [[nodiscard]] const StickerParams& params() const noexcept { return params_; }

    [[nodiscard]] StickerEnergy energy(const core::State& state, const StickerState& stickers) const;

    // Adds the sticker forces to state.fx/fy/fz and returns the energy (see sticker_terms for errors).
    StickerEnergy add_forces(core::State& state, const StickerState& stickers) const;

    // The virial W = -sum s (x) dU/ds of every edge and triplet term, edges in motif order (see sticker_terms
    // for errors).
    [[nodiscard]] stress::Tensor virial(const core::State& state, const StickerState& stickers) const;

    // Reaction step J over dt at fixed positions and momenta. Every pair of stickers closer than R_link
    // and every motif carries a Poisson clock that rings with probability 1 - exp(-rate dt), drawn from
    // Philox counter (step, a, b). Rung events run in an order also drawn from Philox, and each is
    // accepted with min(1, exp(-dH / kT)). Every single event keeps exp(-H / kT) at fixed positions in
    // detailed balance (the clock is the same both ways, a refused event changes nothing), and the random
    // order makes the whole step reversible. Returns the summed dH of the accepted events. When `log` is
    // given, every accepted event is appended to it in the order applied, stamped with step + 1.
    double react(const core::State& state, StickerState& stickers, double dt, double kt, std::uint64_t seed,
                 std::uint64_t step, ReactionCounts& counts, std::vector<ReactionEvent>* log = nullptr);

    // Pairs linked in `graph` may not link in react() from now on; an edge they have now still breaks as usual. Not an
    // equilibrium dynamics, like StickerParams::new_links = false: it measures what the return of these pairs carries.
    // Throws std::invalid_argument when the graph has another number of motifs.
    void forbid_links(const StickerGraph& graph);

    // A motif with a partner in `graph` may link in react() only to its partners there from now on; motifs without one
    // link among themselves as usual. An edge outside this rule that exists now still breaks as usual. Not an
    // equilibrium dynamics either. Throws std::invalid_argument when the graph has another number of motifs.
    void only_links(const StickerGraph& graph);

private:
    struct Event {
        std::uint32_t order;
        std::uint32_t a;
        std::uint32_t b;  // kNoMotif for a D <-> O switch of a
        double accept;    // uniform in (0, 1] for the Metropolis test
    };

    const model::Topology& topology_;
    StickerParams params_;
    forces::BendParams bend_;
    core::State sticker_positions_;  // one entry per motif, for the candidate search
    forces::NeighborList candidates_;
    std::vector<Event> events_;
    [[nodiscard]] bool barred(std::uint32_t a, std::uint32_t b) const noexcept {
        return (forbidden_.motif_count() != 0 && forbidden_.has_edge(a, b)) ||
               (allowed_.motif_count() != 0 && (allowed_.degree(a) != 0 || allowed_.degree(b) != 0) &&
                !allowed_.has_edge(a, b));
    }

    StickerGraph forbidden_;  // no motifs: every pair may link
    StickerGraph allowed_;    // no motifs: every pair may link
};

}  // namespace mnemo::stickers

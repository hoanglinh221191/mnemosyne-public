#pragma once

#include <cstdint>

#include "core/state.hpp"
#include "model/topology.hpp"
#include "stickers/graph.hpp"
#include "stickers/params.hpp"
#include "stress/tensor.hpp"

namespace mnemo::stickers {

struct StickerEnergy {
    double link = 0.0;       // U_link of every edge
    double well = 0.0;       // -eps w A of every edge
    double bind = 0.0;       // g_bind per edge
    double switching = 0.0;  // dg0 per O motif
    double triplet = 0.0;    // U_3

    [[nodiscard]] double total() const noexcept { return link + well + bind + switching + triplet; }
};

// What the term functions read: positions, topology and parameters.
struct TermContext {
    const model::Topology& topology;
    const StickerParams& params;
    const core::State& state;
};

// Edge (a, b) with motif states z_a and z_b: its link, well and bind parts. Adds its forces to *forces
// unless forces is null, and its virial -sum s (x) dU/ds over the separations it depends on (the stickers' and,
// for A_OO, both motifs' directions) to *virial unless virial is null. When the stickers are R_link or more
// apart it returns link = +infinity and adds nothing.
[[nodiscard]] StickerEnergy edge_terms(const TermContext& context, std::uint32_t a, std::uint32_t b,
                                       std::uint8_t z_a, std::uint8_t z_b, core::State* forces,
                                       stress::Tensor* virial = nullptr);

// U_3 of motif a with partners b and c, all three O. Adds its forces to *forces unless forces is null, and its
// virial to *virial unless virial is null.
[[nodiscard]] double triplet_energy(const TermContext& context, std::uint32_t a, std::uint32_t b,
                                    std::uint32_t c, core::State* forces, stress::Tensor* virial = nullptr);

// The triplet term centred on motif a: zero unless a has two partners and all three are O.
[[nodiscard]] double triplet_at(const TermContext& context, const StickerState& stickers, std::uint32_t a,
                                core::State* forces, stress::Tensor* virial = nullptr);

// Sum, over the bend angles centred on the beads of motif a, of 1 - t.t (forces::BendParams gives t): the
// motif's bending energy is kappa(z_a) times this shape factor.
[[nodiscard]] double motif_bend_shape(const model::Topology& topology, const core::State& state, double bend_delta,
                                      std::uint32_t a);

// All sticker terms of the current graph and motif states, adding their forces to *forces unless forces
// is null and their virial to *virial unless virial is null. Throws std::domain_error when linked stickers are
// R_link or more apart (the tether's domain, like a FENE bond at R0) or when the energy is not finite.
[[nodiscard]] StickerEnergy sticker_terms(const TermContext& context, const StickerState& stickers,
                                          core::State* forces, stress::Tensor* virial = nullptr);

}  // namespace mnemo::stickers

#pragma once

#include <cstddef>
#include <cstdint>

#include "core/state.hpp"
#include "forces/params.hpp"
#include "model/topology.hpp"

namespace mnemo::forces {

// The first bond of a pass found at or beyond R0: beads `bead` and `bead + 1`, and its length.
struct FeneOverstretch {
    bool found = false;
    std::uint32_t bead = 0;
    double length = 0.0;
};

// Adds the FENE forces of chains [chain_first, chain_last) to state.fx/fy/fz and returns their energy.
// A bond at or beyond R0 gets no force and is reported in `overstretch`; the caller treats it as an
// error, never as a clipped force.
[[nodiscard]] double add_fene_forces(const model::Topology& topology, core::State& state, const FeneParams& params,
                                     std::size_t chain_first, std::size_t chain_last,
                                     FeneOverstretch& overstretch) noexcept;

}  // namespace mnemo::forces

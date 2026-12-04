#pragma once

#include <cstddef>
#include <cstdint>
#include <span>

#include "core/state.hpp"
#include "forces/params.hpp"
#include "model/topology.hpp"

namespace mnemo::forces {

// Adds the bending forces of chains [chain_first, chain_last) to state.fx/fy/fz and returns their
// energy (BendParams gives the form). motif_state holds one entry per motif: 0 = D, otherwise O.
[[nodiscard]] double add_bend_forces(const model::Topology& topology, core::State& state, const BendParams& params,
                                     std::span<const std::uint8_t> motif_state, std::size_t chain_first,
                                     std::size_t chain_last) noexcept;

}  // namespace mnemo::forces

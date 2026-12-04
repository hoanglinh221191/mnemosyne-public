#pragma once

#include <cstddef>

#include "core/state.hpp"
#include "forces/neighbor_list.hpp"
#include "forces/params.hpp"
#include "forces/wca_kernel.hpp"
#include "simd/isa.hpp"

namespace mnemo::forces {

using WcaKernel = double (*)(const kernels::WcaArgs&) noexcept;

// The WCA kernel for `isa`; the caller checks that the CPU supports it.
[[nodiscard]] WcaKernel wca_kernel_for(simd::Isa isa) noexcept;

// The non-bonded kernel of `params`: WCA alone, or WCA with the attraction (forces/params.hpp).
[[nodiscard]] WcaKernel nonbonded_kernel_for(const ForceFieldParams& params, simd::Isa isa) noexcept;

// Kernel arguments for beads [begin, end).
[[nodiscard]] kernels::WcaArgs wca_args(core::State& state, const NeighborList& list, const ForceFieldParams& params,
                                        std::size_t begin, std::size_t end) noexcept;

}  // namespace mnemo::forces

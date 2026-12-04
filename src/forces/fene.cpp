#include "forces/fene.hpp"

#include <cmath>

namespace mnemo::forces {

double add_fene_forces(const model::Topology& topology, core::State& state, const FeneParams& params,
                       std::size_t chain_first, std::size_t chain_last, FeneOverstretch& overstretch) noexcept {
    const core::Box& box = state.box;
    const double r0_squared = params.r0 * params.r0;
    double energy = 0.0;
    for (std::size_t chain = chain_first; chain < chain_last; ++chain) {
        const std::size_t first = topology.chain_begin[chain];
        const std::size_t last = topology.chain_begin[chain + 1];
        for (std::size_t i = first; i + 1 < last; ++i) {
            // b = r(i+1) - r(i); dU/db = k b / (1 - b^2/R0^2).
            const double bx = core::minimum_image(state.x[i + 1] - state.x[i], box.lx, box.inv_lx);
            const double by = core::minimum_image(state.y[i + 1] - state.y[i], box.ly, box.inv_ly);
            const double bz = core::minimum_image(state.z[i + 1] - state.z[i], box.lz, box.inv_lz);
            const double b2 = bx * bx + by * by + bz * bz;
            const double slack = 1.0 - b2 / r0_squared;
            if (!(slack > 0.0)) {
                if (!overstretch.found) {
                    overstretch = {true, static_cast<std::uint32_t>(i), std::sqrt(b2)};
                }
                continue;
            }
            energy -= 0.5 * params.k * r0_squared * std::log(slack);
            const double f = params.k / slack;
            state.fx[i] += f * bx;
            state.fy[i] += f * by;
            state.fz[i] += f * bz;
            state.fx[i + 1] -= f * bx;
            state.fy[i + 1] -= f * by;
            state.fz[i + 1] -= f * bz;
        }
    }
    return energy;
}

}  // namespace mnemo::forces

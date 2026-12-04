#include "forces/bend.hpp"

#include "forces/bend_angle.hpp"

namespace mnemo::forces {

double add_bend_forces(const model::Topology& topology, core::State& state, const BendParams& params,
                       std::span<const std::uint8_t> motif_state, std::size_t chain_first,
                       std::size_t chain_last) noexcept {
    const core::Box& box = state.box;
    const double delta2 = params.delta * params.delta;
    double energy = 0.0;
    for (std::size_t chain = chain_first; chain < chain_last; ++chain) {
        const std::size_t first = topology.chain_begin[chain];
        const std::size_t last = topology.chain_begin[chain + 1];
        for (std::size_t c = first + 1; c + 1 < last; ++c) {
            const double kappa = bend_constant(topology, params, motif_state, c);
            if (kappa == 0.0) {
                continue;
            }
            // a = r(c) - r(c-1), b = r(c+1) - r(c).
            const double ax = core::minimum_image(state.x[c] - state.x[c - 1], box.lx, box.inv_lx);
            const double ay = core::minimum_image(state.y[c] - state.y[c - 1], box.ly, box.inv_ly);
            const double az = core::minimum_image(state.z[c] - state.z[c - 1], box.lz, box.inv_lz);
            const double bx = core::minimum_image(state.x[c + 1] - state.x[c], box.lx, box.inv_lx);
            const double by = core::minimum_image(state.y[c + 1] - state.y[c], box.ly, box.inv_ly);
            const double bz = core::minimum_image(state.z[c + 1] - state.z[c], box.lz, box.inv_lz);
            const BendAngle angle = bend_angle(kappa, delta2, ax, ay, az, bx, by, bz);
            energy += angle.energy;

            // F = -dU/dr with a = r(c) - r(c-1) and b = r(c+1) - r(c).
            state.fx[c - 1] += angle.gax;
            state.fy[c - 1] += angle.gay;
            state.fz[c - 1] += angle.gaz;
            state.fx[c] += angle.gbx - angle.gax;
            state.fy[c] += angle.gby - angle.gay;
            state.fz[c] += angle.gbz - angle.gaz;
            state.fx[c + 1] -= angle.gbx;
            state.fy[c + 1] -= angle.gby;
            state.fz[c + 1] -= angle.gbz;
        }
    }
    return energy;
}

}  // namespace mnemo::forces

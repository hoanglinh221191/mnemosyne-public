#include "stress/backbone.hpp"

#include <algorithm>
#include <cstddef>
#include <vector>

#include "forces/bend_angle.hpp"

namespace mnemo::stress {
namespace {

// The force field's block rule, so that the same chains go together.
constexpr std::size_t kMaxBlocks = 64;

// Non-bonded pairs i < j with i in [first, last). The force on i is f_over_r r_ij, as in kernels::wca_scalar and
// kernels::attraction_scalar, so the pair adds f_over_r r_ij (x) r_ij: the LJ force inside the WCA core, lambda
// times it out to the attraction's cutoff when the attraction is on. With epsilon = 0 the force field skips
// these pairs, and so does this.
Tensor wca_virial(const forces::ForceFieldParams& field, const forces::NeighborList& list, const core::State& state,
                  std::size_t first, std::size_t last) noexcept {
    Tensor w;
    const forces::WcaParams& params = field.wca;
    if (params.epsilon == 0.0) {
        return w;
    }
    const double core = forces::wca_cutoff(params);
    const double core2 = core * core;
    const bool attraction = forces::has_attraction(field);
    const double cutoff2 = attraction ? field.attraction.cutoff * field.attraction.cutoff : core2;
    const double lambda = field.attraction.lambda;
    const double sigma2 = params.sigma * params.sigma;
    const double twentyfour_epsilon = 24.0 * params.epsilon;
    const core::Box& box = state.box;
    const std::vector<std::uint32_t>& offsets = list.offsets();
    const std::vector<std::uint32_t>& neighbors = list.neighbors();
    for (std::size_t i = first; i < last; ++i) {
        for (std::uint32_t k = offsets[i]; k < offsets[i + 1]; ++k) {
            const std::uint32_t j = neighbors[k];
            if (j <= i) {
                continue;
            }
            const double dx = core::minimum_image(state.x[i] - state.x[j], box.lx, box.inv_lx);
            const double dy = core::minimum_image(state.y[i] - state.y[j], box.ly, box.inv_ly);
            const double dz = core::minimum_image(state.z[i] - state.z[j], box.lz, box.inv_lz);
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (!(r2 < cutoff2)) {
                continue;
            }
            const double inv_r2 = 1.0 / r2;
            const double s2 = sigma2 * inv_r2;
            const double s6 = s2 * s2 * s2;
            const double s12 = s6 * s6;
            const double lj_f_over_r = twentyfour_epsilon * (2.0 * s12 - s6) * inv_r2;
            const double f_over_r = attraction && !(r2 < core2) ? lambda * lj_f_over_r : lj_f_over_r;
            add_outer(w, dx, dy, dz, f_over_r * dx, f_over_r * dy, f_over_r * dz);
        }
    }
    return w;
}

// Bonds b = r(i+1) - r(i) of chains [chain_first, chain_last): dU/db = k b / (1 - b^2 / R0^2) (forces/fene.cpp).
Tensor fene_virial(const model::Topology& topology, const forces::FeneParams& params, const core::State& state,
                   std::size_t chain_first, std::size_t chain_last) noexcept {
    Tensor w;
    const core::Box& box = state.box;
    const double r0_squared = params.r0 * params.r0;
    for (std::size_t chain = chain_first; chain < chain_last; ++chain) {
        const std::size_t first = topology.chain_begin[chain];
        const std::size_t last = topology.chain_begin[chain + 1];
        for (std::size_t i = first; i + 1 < last; ++i) {
            const double bx = core::minimum_image(state.x[i + 1] - state.x[i], box.lx, box.inv_lx);
            const double by = core::minimum_image(state.y[i + 1] - state.y[i], box.ly, box.inv_ly);
            const double bz = core::minimum_image(state.z[i + 1] - state.z[i], box.lz, box.inv_lz);
            const double slack = 1.0 - (bx * bx + by * by + bz * bz) / r0_squared;
            if (!(slack > 0.0)) {
                continue;
            }
            const double f = params.k / slack;
            add_separation_virial(w, bx, by, bz, f * bx, f * by, f * bz);
        }
    }
    return w;
}

// Bend angles of chains [chain_first, chain_last), from the gradients the force field turns into forces.
Tensor bend_virial(const model::Topology& topology, const forces::BendParams& params,
                   std::span<const std::uint8_t> motif_state, const core::State& state, std::size_t chain_first,
                   std::size_t chain_last) noexcept {
    Tensor w;
    const core::Box& box = state.box;
    const double delta2 = params.delta * params.delta;
    for (std::size_t chain = chain_first; chain < chain_last; ++chain) {
        const std::size_t first = topology.chain_begin[chain];
        const std::size_t last = topology.chain_begin[chain + 1];
        for (std::size_t c = first + 1; c + 1 < last; ++c) {
            const double kappa = forces::bend_constant(topology, params, motif_state, c);
            if (kappa == 0.0) {
                continue;
            }
            const double ax = core::minimum_image(state.x[c] - state.x[c - 1], box.lx, box.inv_lx);
            const double ay = core::minimum_image(state.y[c] - state.y[c - 1], box.ly, box.inv_ly);
            const double az = core::minimum_image(state.z[c] - state.z[c - 1], box.lz, box.inv_lz);
            const double bx = core::minimum_image(state.x[c + 1] - state.x[c], box.lx, box.inv_lx);
            const double by = core::minimum_image(state.y[c + 1] - state.y[c], box.ly, box.inv_ly);
            const double bz = core::minimum_image(state.z[c + 1] - state.z[c], box.lz, box.inv_lz);
            const forces::BendAngle angle = forces::bend_angle(kappa, delta2, ax, ay, az, bx, by, bz);
            add_separation_virial(w, ax, ay, az, angle.gax, angle.gay, angle.gaz);
            add_separation_virial(w, bx, by, bz, angle.gbx, angle.gby, angle.gbz);
        }
    }
    return w;
}

}  // namespace

BackboneVirial backbone_virial(const model::Topology& topology, const forces::ForceFieldParams& params,
                               const forces::NeighborList& list, const core::State& state,
                               std::span<const std::uint8_t> motif_state, exec::Executor& executor) {
    const std::size_t blocks = std::min(kMaxBlocks, topology.chain_count);
    std::vector<BackboneVirial> block_virial(blocks);
    executor.for_blocks(topology.chain_count, blocks,
                        [&](std::size_t chain_first, std::size_t chain_last, std::size_t block) {
                            BackboneVirial& w = block_virial[block];
                            w.wca = wca_virial(params, list, state, topology.chain_begin[chain_first],
                                               topology.chain_begin[chain_last]);
                            w.fene = fene_virial(topology, params.fene, state, chain_first, chain_last);
                            w.bend = bend_virial(topology, params.bend, motif_state, state, chain_first, chain_last);
                        });
    BackboneVirial total;
    for (const BackboneVirial& w : block_virial) {
        total.wca += w.wca;
        total.fene += w.fene;
        total.bend += w.bend;
    }
    return total;
}

}  // namespace mnemo::stress

#include "stickers/terms.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>

#include "stickers/geometry.hpp"

namespace mnemo::stickers {
namespace {

double pair_epsilon(const StickerParams& params, std::uint8_t z_a, std::uint8_t z_b) noexcept {
    if (z_a != 0 && z_b != 0) {
        return params.eps_oo;
    }
    return (z_a != 0 || z_b != 0) ? params.eps_do : params.eps_dd;
}

// The virial of the dependence on the separation s: w -= s (x) dU/ds.
void add_virial(stress::Tensor& w, Vec3 s, Vec3 gradient) noexcept {
    stress::add_separation_virial(w, s.x, s.y, s.z, gradient.x, gradient.y, gradient.z);
}

}  // namespace

StickerEnergy edge_terms(const TermContext& context, std::uint32_t a, std::uint32_t b, std::uint8_t z_a,
                         std::uint8_t z_b, core::State* forces, stress::Tensor* virial) {
    const StickerParams& params = context.params;
    const model::Topology& topology = context.topology;
    const core::State& state = context.state;
    const std::size_t sticker_a = topology.motif_sticker[a];
    const std::size_t sticker_b = topology.motif_sticker[b];
    const Vec3 v = separation(state, sticker_a, sticker_b);
    const double r = std::sqrt(dot(v, v));

    StickerEnergy energy;
    if (!(r < params.link_r0)) {
        energy.link = std::numeric_limits<double>::infinity();
        return energy;
    }
    // Tether: flat up to r_f, then -nu ln(1 - x^2) with x = (r - r_f) / (R_link - r_f).
    double link_radial = 0.0;  // dU_link/dr / r
    if (r > params.link_flat) {
        const double width = params.link_r0 - params.link_flat;
        const double stretch = r - params.link_flat;
        const double slack = 1.0 - (stretch * stretch) / (width * width);
        if (!(slack > 0.0)) {
            energy.link = std::numeric_limits<double>::infinity();
            return energy;
        }
        energy.link = -params.link_nu * std::log(slack);
        link_radial = 2.0 * params.link_nu * stretch / (width * width * slack * r);
    }
    const double offset = r - params.well_center;
    const double inverse_width2 = 1.0 / (params.well_width * params.well_width);
    const double well = std::exp(-0.5 * offset * offset * inverse_width2);
    const double epsilon = pair_epsilon(params, z_a, z_b);
    energy.bind = params.g_bind;

    const bool derivatives = forces != nullptr || virial != nullptr;
    double anisotropy = 1.0;
    Vec3 gradient_v{};  // dU/dv beyond the radial part, from A_OO's dependence on e
    if (z_a != 0 && z_b != 0) {
        const double delta2 = params.delta * params.delta;
        const Regularized ta = regularize(separation(state, topology.motif_first[a], topology.motif_last[a]), delta2);
        const Regularized tb = regularize(separation(state, topology.motif_first[b], topology.motif_last[b]), delta2);
        const Regularized e = regularize(v, delta2);
        const double c_tt = dot(ta.unit, tb.unit);
        const double c_ae = dot(ta.unit, e.unit);
        const double c_be = dot(tb.unit, e.unit);
        const double side_a = 1.0 - c_ae * c_ae;
        const double side_b = 1.0 - c_be * c_be;
        anisotropy = params.a0 + (1.0 - params.a0) * c_tt * c_tt * side_a * side_b;
        if (derivatives) {
            // P = c_tt^2 side_a side_b and dU/dP = -eps w (1 - a0).
            const double scale = -epsilon * well * (1.0 - params.a0);
            const double c_tt2 = c_tt * c_tt;
            const Vec3 dp_dta = (2.0 * c_tt * side_a * side_b) * tb.unit + (-2.0 * c_tt2 * c_ae * side_b) * e.unit;
            const Vec3 dp_dtb = (2.0 * c_tt * side_a * side_b) * ta.unit + (-2.0 * c_tt2 * c_be * side_a) * e.unit;
            const Vec3 dp_de = (-2.0 * c_tt2 * c_ae * side_b) * ta.unit + (-2.0 * c_tt2 * c_be * side_a) * tb.unit;
            // t_a follows d_a = r(last_a) - r(first_a), and likewise for b.
            const Vec3 gradient_da = scale * pull_back(ta, dp_dta);
            const Vec3 gradient_db = scale * pull_back(tb, dp_dtb);
            if (forces != nullptr) {
                add_force(*forces, topology.motif_last[a], -gradient_da);
                add_force(*forces, topology.motif_first[a], gradient_da);
                add_force(*forces, topology.motif_last[b], -gradient_db);
                add_force(*forces, topology.motif_first[b], gradient_db);
            }
            if (virial != nullptr) {
                add_virial(*virial, ta.v, gradient_da);
                add_virial(*virial, tb.v, gradient_db);
            }
            gradient_v = scale * pull_back(e, dp_de);
        }
    }
    energy.well = -epsilon * well * anisotropy;

    if (derivatives) {
        // dU_link/dv = link_radial v; d(-eps A w)/dv = eps A w (r - r_w) / l_w^2 v / r.
        double radial = link_radial;
        if (r > 0.0) {
            radial += epsilon * anisotropy * well * offset * inverse_width2 / r;
        }
        const Vec3 gradient = radial * v + gradient_v;  // dU/dv with v = r(sticker_b) - r(sticker_a)
        if (forces != nullptr) {
            add_force(*forces, sticker_b, -gradient);
            add_force(*forces, sticker_a, gradient);
        }
        if (virial != nullptr) {
            add_virial(*virial, v, gradient);
        }
    }
    return energy;
}

double triplet_energy(const TermContext& context, std::uint32_t a, std::uint32_t b, std::uint32_t c,
                      core::State* forces, stress::Tensor* virial) {
    const StickerParams& params = context.params;
    const model::Topology& topology = context.topology;
    const std::size_t sticker_a = topology.motif_sticker[a];
    const std::size_t sticker_b = topology.motif_sticker[b];
    const std::size_t sticker_c = topology.motif_sticker[c];
    const double delta2 = params.delta * params.delta;
    const Regularized e_ab = regularize(separation(context.state, sticker_a, sticker_b), delta2);
    const Regularized e_ac = regularize(separation(context.state, sticker_a, sticker_c), delta2);
    const double energy = -params.eps3 + params.kappa_s * (1.0 + dot(e_ab.unit, e_ac.unit));
    if (forces != nullptr || virial != nullptr) {
        const Vec3 gradient_ab = params.kappa_s * pull_back(e_ab, e_ac.unit);  // dU/dv_ab
        const Vec3 gradient_ac = params.kappa_s * pull_back(e_ac, e_ab.unit);  // dU/dv_ac
        if (forces != nullptr) {
            add_force(*forces, sticker_b, -gradient_ab);
            add_force(*forces, sticker_c, -gradient_ac);
            add_force(*forces, sticker_a, gradient_ab + gradient_ac);
        }
        if (virial != nullptr) {
            add_virial(*virial, e_ab.v, gradient_ab);
            add_virial(*virial, e_ac.v, gradient_ac);
        }
    }
    return energy;
}

double triplet_at(const TermContext& context, const StickerState& stickers, std::uint32_t a, core::State* forces,
                  stress::Tensor* virial) {
    const std::array<std::uint32_t, 2>& partners = stickers.graph.partners(a);
    if (partners[1] == kNoMotif) {
        return 0.0;  // slots are sorted with an empty one last, so this means fewer than two partners
    }
    if (stickers.z[a] == 0 || stickers.z[partners[0]] == 0 || stickers.z[partners[1]] == 0) {
        return 0.0;
    }
    return triplet_energy(context, a, partners[0], partners[1], forces, virial);
}

double motif_bend_shape(const model::Topology& topology, const core::State& state, double bend_delta,
                        std::uint32_t a) {
    const std::uint32_t chain = topology.motif_chain[a];
    const std::size_t inner_first = std::max<std::size_t>(topology.motif_first[a], topology.chain_begin[chain] + 1);
    const std::size_t inner_last = std::min<std::size_t>(topology.motif_last[a], topology.chain_begin[chain + 1] - 2);
    const double delta2 = bend_delta * bend_delta;
    double shape = 0.0;
    for (std::size_t c = inner_first; c <= inner_last; ++c) {
        const Regularized before = regularize(separation(state, c - 1, c), delta2);
        const Regularized after = regularize(separation(state, c, c + 1), delta2);
        shape += 1.0 - dot(before.unit, after.unit);
    }
    return shape;
}

StickerEnergy sticker_terms(const TermContext& context, const StickerState& stickers, core::State* forces,
                            stress::Tensor* virial) {
    StickerEnergy total;
    const auto motifs = static_cast<std::uint32_t>(stickers.graph.motif_count());
    for (std::uint32_t a = 0; a < motifs; ++a) {
        for (const std::uint32_t b : stickers.graph.partners(a)) {
            if (b == kNoMotif || b < a) {
                continue;
            }
            const StickerEnergy edge = edge_terms(context, a, b, stickers.z[a], stickers.z[b], forces, virial);
            if (!std::isfinite(edge.link)) {
                const std::size_t sticker_a = context.topology.motif_sticker[a];
                const std::size_t sticker_b = context.topology.motif_sticker[b];
                const Vec3 v = separation(context.state, sticker_a, sticker_b);
                throw std::domain_error(std::format(
                    "sticker link {}-{} (beads {}-{}) is {:.6g} long, at or beyond R_link = {:.6g}", a, b,
                    sticker_a, sticker_b, std::sqrt(dot(v, v)), context.params.link_r0));
            }
            total.link += edge.link;
            total.well += edge.well;
            total.bind += edge.bind;
        }
        total.triplet += triplet_at(context, stickers, a, forces, virial);
        if (stickers.z[a] != 0) {
            total.switching += context.params.dg0;
        }
    }
    if (!std::isfinite(total.total())) {
        throw std::domain_error(std::format("non-finite sticker energy (link {:.6g}, well {:.6g}, triplet {:.6g})",
                                            total.link, total.well, total.triplet));
    }
    return total;
}

}  // namespace mnemo::stickers

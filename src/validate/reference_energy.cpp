#include "validate/reference_energy.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>

namespace mnemo::validate {
namespace {

constexpr double kInfinity = std::numeric_limits<double>::infinity();

double dot(const Vec& a, const Vec& b) noexcept { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

// to - from, by the minimum image when box is given.
Vec difference(const Vec& to, const Vec& from, const core::Box* box) noexcept {
    Vec d{to[0] - from[0], to[1] - from[1], to[2] - from[2]};
    if (box != nullptr) {
        d[0] = core::minimum_image(d[0], box->lx, box->inv_lx);
        d[1] = core::minimum_image(d[1], box->ly, box->inv_ly);
        d[2] = core::minimum_image(d[2], box->lz, box->inv_lz);
    }
    return d;
}

// v / sqrt(v^2 + delta^2)
Vec regularised(const Vec& v, double delta) noexcept {
    const double scale = 1.0 / std::sqrt(dot(v, v) + delta * delta);
    return {v[0] * scale, v[1] * scale, v[2] * scale};
}

// A non-bonded pair: WCA, 4 eps [(sigma/r)^12 - (sigma/r)^6] + eps below 2^(1/6) sigma, plus the attraction
// lambda [U_LJ(max(r, 2^(1/6) sigma)) - U_LJ(r_c)] below r_c when lambda > 0.
double wca(const forces::ForceFieldParams& field, double r2) noexcept {
    const forces::WcaParams& params = field.wca;
    if (params.epsilon == 0.0) {
        return 0.0;
    }
    const double sigma2 = params.sigma * params.sigma;
    const double core2 = std::cbrt(2.0) * sigma2;  // (2^(1/6))^2 = 2^(1/3)
    const auto lj = [&](double s2) {
        const double s6 = s2 * s2 * s2;
        return 4.0 * params.epsilon * (s6 * s6 - s6);
    };
    double energy = r2 < core2 ? lj(sigma2 / r2) + params.epsilon : 0.0;
    const double lambda = field.attraction.lambda;
    const double cutoff2 = field.attraction.cutoff * field.attraction.cutoff;
    if (lambda > 0.0 && r2 < cutoff2) {
        energy += lambda * (lj(sigma2 / std::max(r2, core2)) - lj(sigma2 / cutoff2));
    }
    return energy;
}

// -(k R0^2 / 2) ln[1 - (b / R0)^2].
double fene(const forces::FeneParams& params, double b2) noexcept {
    const double x2 = b2 / (params.r0 * params.r0);
    return x2 >= 1.0 ? kInfinity : -0.5 * params.k * params.r0 * params.r0 * std::log(1.0 - x2);
}

// 1 - t(c-1, c) . t(c, c+1) with t(a, b) = (r_b - r_a) / sqrt(|r_b - r_a|^2 + delta^2).
double bend_shape_at(std::span<const Vec> x, std::size_t c, double delta) noexcept {
    const Vec in = regularised(difference(x[c], x[c - 1], nullptr), delta);
    const Vec out = regularised(difference(x[c + 1], x[c], nullptr), delta);
    return 1.0 - dot(in, out);
}

Vec motif_direction(const ReferenceModel& model, std::span<const Vec> x) noexcept {
    return regularised(difference(x[model.shape.last], x[model.shape.first], nullptr), model.stickers.delta);
}

}  // namespace

MoleculeShape molecule_shape(const model::ChainSpec& spec) {
    if (spec.motifs != 1) {
        throw std::invalid_argument(std::format("a reference molecule carries one motif, not {}", spec.motifs));
    }
    const model::Topology topology = model::make_uniform_topology(1, spec);
    MoleculeShape shape;
    shape.beads = topology.bead_count();
    shape.in_motif.resize(shape.beads);
    for (std::size_t bead = 0; bead < shape.beads; ++bead) {
        shape.in_motif[bead] = topology.bead_motif[bead] >= 0 ? 1 : 0;
    }
    shape.first = topology.motif_first[0];
    shape.last = topology.motif_last[0];
    shape.sticker = topology.motif_sticker[0];
    return shape;
}

double intramolecular_energy(const ReferenceModel& model, std::span<const Vec> x, double kappa_motif) {
    const forces::ForceFieldParams& backbone = model.backbone;
    double energy = 0.0;
    for (std::size_t i = 0; i + 1 < x.size(); ++i) {
        const Vec bond = difference(x[i + 1], x[i], nullptr);
        energy += fene(backbone.fene, dot(bond, bond));
    }
    if (!std::isfinite(energy)) {
        return kInfinity;
    }
    for (std::size_t i = 0; i < x.size(); ++i) {
        for (std::size_t j = i + 1; j < x.size(); ++j) {
            const Vec d = difference(x[j], x[i], nullptr);
            energy += wca(backbone, dot(d, d));
        }
    }
    for (std::size_t c = 1; c + 1 < x.size(); ++c) {
        const double kappa = model.shape.in_motif[c] != 0 ? kappa_motif : backbone.bend.kappa_spacer;
        if (kappa != 0.0) {
            energy += kappa * bend_shape_at(x, c, backbone.bend.delta);
        }
    }
    return energy;
}

double motif_bend_shape(const ReferenceModel& model, std::span<const Vec> x) {
    double shape = 0.0;
    for (std::size_t c = 1; c + 1 < x.size(); ++c) {
        if (model.shape.in_motif[c] != 0) {
            shape += bend_shape_at(x, c, model.backbone.bend.delta);
        }
    }
    return shape;
}

double wca_between(const ReferenceModel& model, std::span<const Vec> a, std::span<const Vec> b,
                   const core::Box* box) {
    double energy = 0.0;
    for (const Vec& p : a) {
        for (const Vec& q : b) {
            const Vec d = difference(q, p, box);
            energy += wca(model.backbone, dot(d, d));
        }
    }
    return energy;
}

double edge_energy(const ReferenceModel& model, std::span<const Vec> a, std::span<const Vec> b, std::uint8_t z_a,
                   std::uint8_t z_b, const core::Box* box) {
    const stickers::StickerParams& p = model.stickers;
    const Vec d = difference(b[model.shape.sticker], a[model.shape.sticker], box);
    const double r = std::sqrt(dot(d, d));
    if (r >= p.link_r0) {
        return kInfinity;
    }
    double link = 0.0;
    if (r > p.link_flat) {
        const double x = (r - p.link_flat) / (p.link_r0 - p.link_flat);
        link = -p.link_nu * std::log(1.0 - x * x);
    }
    const double well = std::exp(-(r - p.well_center) * (r - p.well_center) / (2.0 * p.well_width * p.well_width));
    double eps = p.eps_dd;
    double orientation = 1.0;
    if (z_a != 0 && z_b != 0) {
        eps = p.eps_oo;
        const Vec t_a = motif_direction(model, a);
        const Vec t_b = motif_direction(model, b);
        const Vec e = regularised(d, p.delta);
        const double tt = dot(t_a, t_b);
        const double ae = dot(t_a, e);
        const double be = dot(t_b, e);
        orientation = p.a0 + (1.0 - p.a0) * tt * tt * (1.0 - ae * ae) * (1.0 - be * be);
    } else if (z_a != 0 || z_b != 0) {
        eps = p.eps_do;
    }
    return link + p.g_bind - eps * well * orientation;
}

double triplet_energy(const ReferenceModel& model, std::span<const Vec> centre, std::span<const Vec> left,
                      std::span<const Vec> right, const core::Box* box) {
    const std::size_t s = model.shape.sticker;
    const Vec e_left = regularised(difference(left[s], centre[s], box), model.stickers.delta);
    const Vec e_right = regularised(difference(right[s], centre[s], box), model.stickers.delta);
    return -model.stickers.eps3 + model.stickers.kappa_s * (1.0 + dot(e_left, e_right));
}

double straightness(const ReferenceModel& model, std::span<const Vec> centre, std::span<const Vec> left,
                    std::span<const Vec> right, const core::Box* box) {
    const std::size_t s = model.shape.sticker;
    const Vec l = difference(left[s], centre[s], box);
    const Vec r = difference(right[s], centre[s], box);
    return -dot(l, r) / std::sqrt(dot(l, l) * dot(r, r));
}

}  // namespace mnemo::validate

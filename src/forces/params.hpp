#pragma once

namespace mnemo::forces {

// Purely repulsive Lennard-Jones between every pair of beads, bonded or not (Kremer-Grest):
// U = 4 epsilon [(sigma/r)^12 - (sigma/r)^6] + epsilon for r < 2^(1/6) sigma, zero beyond.
struct WcaParams {
    double epsilon = 1.0;
    double sigma = 1.0;
};

// Backbone bonds: U = -(k R0^2 / 2) ln[1 - (b/R0)^2] for b < R0. A bond reaching R0 is an error.
struct FeneParams {
    double k = 30.0;
    double r0 = 1.5;
};

// Bending: U = sum over inner beads c of kappa(c) [1 - t(c-1, c) . t(c, c+1)] with regularised
// tangents t(a, b) = (r_b - r_a) / sqrt(|r_b - r_a|^2 + delta^2). kappa(c) is kappa_spacer when bead c
// belongs to no motif, otherwise kappa_d or kappa_o by the state of the motif that owns c. The values
// are placeholders until the pilot sets them.
struct BendParams {
    double kappa_spacer = 0.0;
    double kappa_d = 0.0;
    double kappa_o = 0.0;
    double delta = 0.1;
};

// Non-specific attraction between every pair of beads (the solvent quality of an implicit solvent), on top
// of WCA with its epsilon and sigma: the Ashbaugh-Hatch split of a Lennard-Jones pair,
//   U_att(r) = lambda [U_LJ(max(r, 2^(1/6) sigma)) - U_LJ(r_c)] for r < r_c, zero beyond,
// with U_LJ = 4 epsilon [(sigma/r)^12 - (sigma/r)^6]. Inside the WCA core it is the constant
// lambda (-epsilon - U_LJ(r_c)) and adds no force, so WCA + U_att is a Lennard-Jones pair whose well is lambda
// epsilon deep, shifted to zero at r_c: lambda = 1 is the full LJ pair cut at r_c, lambda = 0 (the default)
// is WCA alone. The energy is continuous at 2^(1/6) sigma and r_c; the force jumps by lambda F_LJ(r_c) at r_c.
struct AttractionParams {
    double lambda = 0.0;
    double cutoff = 2.5;  // r_c (sigma units, like the WCA sigma)
};

struct ForceFieldParams {
    WcaParams wca{};
    FeneParams fene{};
    BendParams bend{};
    AttractionParams attraction{};
    double neighbor_skin = 0.3;
};

[[nodiscard]] constexpr double wca_cutoff(const WcaParams& params) noexcept {
    return 1.1224620483093729814 * params.sigma;  // 2^(1/6) sigma
}

[[nodiscard]] constexpr bool has_attraction(const ForceFieldParams& params) noexcept {
    return params.attraction.lambda > 0.0 && params.wca.epsilon > 0.0;
}

// The range of the non-bonded pair force: the WCA core, or r_c with the attraction on.
[[nodiscard]] constexpr double nonbonded_cutoff(const ForceFieldParams& params) noexcept {
    return has_attraction(params) ? params.attraction.cutoff : wca_cutoff(params.wca);
}

// lambda U_LJ(r_c): the shift that brings the attraction to zero at its cutoff.
[[nodiscard]] constexpr double attraction_shift(const ForceFieldParams& params) noexcept {
    const double s2 = params.wca.sigma * params.wca.sigma / (params.attraction.cutoff * params.attraction.cutoff);
    const double s6 = s2 * s2 * s2;
    return params.attraction.lambda * 4.0 * params.wca.epsilon * (s6 * s6 - s6);
}

}  // namespace mnemo::forces

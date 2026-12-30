#pragma once

namespace mnemo::stickers {

// The sticker layer of plan v02. Every motif has one sticker bead and at most two partners: an
// unlabelled simple graph G on motifs, shared by the D and O states. For an edge (a, b) whose stickers
// are r < R_link apart,
//   U_edge = U_link(r) + g_bind - eps_{z_a z_b} w(r) A_{z_a z_b},   w(r) = exp(-(r - r_w)^2 / (2 l_w^2)),
//   U_link = 0 for r <= r_f,   -nu ln(1 - x^2) with x = (r - r_f) / (R_link - r_f) for r_f < r < R_link,
//   A_DD = A_DO = 1,   A_OO = a0 + (1 - a0) (t_a.t_b)^2 [1 - (t_a.e)^2] [1 - (t_b.e)^2],
// where t is the regularised direction of a motif (first to last bead) and e the regularised sticker
// separation, both v / sqrt(v^2 + delta^2). A motif with two partners b and c adds, when all three are O,
//   U_3 = -eps3 + kappa_s (1 + e_ab . e_ac),
// and every O motif costs dg0. kappa_s > (eps + 2 eps3) / 3 keeps closed bundles of up to six motifs
// above an open ladder. The values are placeholders until the pilot sets them.
//
// The tether only keeps a link shorter than R_link, which detailed balance needs (an edge event happens
// only within R_link); binding is left to eps, w, A and g_bind. Near the wall the Boltzmann weight of a
// link vanishes as (R_link - r)^nu, and an MD step crosses the wall when a link comes within about v dt
// of it, so nu must be large: 30 is close to the backbone FENE's k R0^2 / 2 = 33.75. The FENE form from
// r = 0 used before (r_f = 0, nu = link_k R_link^2 / 2 = 2.25 at link_k = 2) let a link cross R_link
// about once per 1.8e7 link-steps at dt = 0.005, and stiffening it charged the contact so much that
// links stopped forming (0.4 edges on 4096 beads at link_k = 10). The wall's curvature at r_f,
// 2 nu / (R_link - r_f)^2 = 667 at the defaults, gives a frequency close to that of a backbone bond.
struct StickerParams {
    bool enabled = true;
    double link_flat = 1.2;    // r_f, sigma: the tether is flat up to here
    double link_nu = 30.0;     // nu, epsilon: strength of the tether's wall at R_link
    double link_r0 = 1.5;      // R_link, sigma
    double well_center = 1.0;  // r_w, sigma
    double well_width = 0.25;  // l_w, sigma
    double eps_dd = 2.0;
    double eps_do = 2.0;
    double eps_oo = 4.0;
    double a0 = 0.2;
    double g_bind = 0.0;
    double dg0 = 2.0;
    double eps3 = 1.0;
    double kappa_s = 3.0;
    double delta = 0.1;         // sigma
    double bond_rate = 1.0;     // attempt rate nu exp(-B / kT) of making or breaking an edge, 1 / tau0
    double switch_rate = 0.01;  // attempt rate of a D <-> O switch, 1 / tau0
    // -new-links off: false refuses every event that would make an edge; edges break as before, by the same clocks
    // and random numbers. Not an equilibrium dynamics: it measures what the edges present at the start carry on their own.
    bool new_links = true;
};

// Throws std::invalid_argument naming the first parameter out of range.
void validate(const StickerParams& params);

}  // namespace mnemo::stickers

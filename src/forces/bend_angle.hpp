#pragma once

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

#include "forces/params.hpp"
#include "model/topology.hpp"

namespace mnemo::forces {

// The bending constant of the angle centred on bead `centre`: kappa_spacer when it belongs to no motif,
// otherwise kappa_d or kappa_o by the state of its motif (0 = D, otherwise O).
[[nodiscard]] inline double bend_constant(const model::Topology& topology, const BendParams& params,
                                          std::span<const std::uint8_t> motif_state, std::size_t centre) noexcept {
    const std::int32_t motif = topology.bead_motif[centre];
    if (motif < 0) {
        return params.kappa_spacer;
    }
    return motif_state[static_cast<std::size_t>(motif)] != 0 ? params.kappa_o : params.kappa_d;
}

// One bend angle, U = kappa (1 - t_a . t_b), with the bond vectors a = r(c) - r(c-1) and b = r(c+1) - r(c) and
// t_a = a / s_a, s_a = sqrt(a^2 + delta^2): its energy and the gradients dU/da and dU/db. The force field turns
// the gradients into forces, the stress tensor into the virial -a (x) dU/da - b (x) dU/db, so both use the same
// numbers.
struct BendAngle {
    double energy = 0.0;
    double gax = 0.0;  // dU/da
    double gay = 0.0;
    double gaz = 0.0;
    double gbx = 0.0;  // dU/db
    double gby = 0.0;
    double gbz = 0.0;
};

[[nodiscard]] inline BendAngle bend_angle(double kappa, double delta2, double ax, double ay, double az, double bx,
                                          double by, double bz) noexcept {
    const double inv_sa = 1.0 / std::sqrt(ax * ax + ay * ay + az * az + delta2);
    const double inv_sb = 1.0 / std::sqrt(bx * bx + by * by + bz * bz + delta2);
    const double tax = ax * inv_sa;
    const double tay = ay * inv_sa;
    const double taz = az * inv_sa;
    const double tbx = bx * inv_sb;
    const double tby = by * inv_sb;
    const double tbz = bz * inv_sb;
    BendAngle angle;
    angle.energy = kappa * (1.0 - (tax * tbx + tay * tby + taz * tbz));

    // dU/da = -kappa / s_a [t_b - a (a . t_b) / s_a^2], and the same with a and b swapped.
    const double a_tb = (ax * tbx + ay * tby + az * tbz) * inv_sa * inv_sa;
    const double b_ta = (bx * tax + by * tay + bz * taz) * inv_sb * inv_sb;
    const double ga = -kappa * inv_sa;
    const double gb = -kappa * inv_sb;
    angle.gax = ga * (tbx - ax * a_tb);
    angle.gay = ga * (tby - ay * a_tb);
    angle.gaz = ga * (tbz - az * a_tb);
    angle.gbx = gb * (tax - bx * b_ta);
    angle.gby = gb * (tay - by * b_ta);
    angle.gbz = gb * (taz - bz * b_ta);
    return angle;
}

}  // namespace mnemo::forces

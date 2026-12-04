// Reference WCA kernel; the SIMD kernels are tested against it.
#include <cmath>
#include <cstddef>
#include <cstdint>

#include "forces/wca_kernel.hpp"

namespace mnemo::forces::kernels {

double wca_scalar(const WcaArgs& a) noexcept {
    const double four_epsilon = 4.0 * a.epsilon;
    const double twentyfour_epsilon = 24.0 * a.epsilon;
    double energy = 0.0;
    for (std::size_t i = a.begin; i < a.end; ++i) {
        double force_x = 0.0;
        double force_y = 0.0;
        double force_z = 0.0;
        double pair_energy = 0.0;
        for (std::uint32_t k = a.offsets[i]; k < a.offsets[i + 1]; ++k) {
            const std::uint32_t j = a.neighbors[k];
            double dx = a.x[i] - a.x[j];
            double dy = a.y[i] - a.y[j];
            double dz = a.z[i] - a.z[j];
            dx -= a.lx * std::nearbyint(dx * a.inv_lx);
            dy -= a.ly * std::nearbyint(dy * a.inv_ly);
            dz -= a.lz * std::nearbyint(dz * a.inv_lz);
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (!(r2 < a.cutoff2)) {
                continue;
            }
            const double inv_r2 = 1.0 / r2;
            const double s2 = a.sigma2 * inv_r2;
            const double s6 = s2 * s2 * s2;
            const double s12 = s6 * s6;
            pair_energy += four_epsilon * (s12 - s6) + a.epsilon;
            const double f_over_r = twentyfour_epsilon * (2.0 * s12 - s6) * inv_r2;
            force_x += f_over_r * dx;
            force_y += f_over_r * dy;
            force_z += f_over_r * dz;
        }
        a.fx[i] = force_x;
        a.fy[i] = force_y;
        a.fz[i] = force_z;
        energy += 0.5 * pair_energy;
    }
    return energy;
}

double attraction_scalar(const WcaArgs& a) noexcept {
    const double four_epsilon = 4.0 * a.epsilon;
    const double twentyfour_epsilon = 24.0 * a.epsilon;
    const double core_offset = a.epsilon * (1.0 - a.lambda);  // epsilon (WCA) - lambda epsilon (attraction)
    double energy = 0.0;
    for (std::size_t i = a.begin; i < a.end; ++i) {
        double force_x = 0.0;
        double force_y = 0.0;
        double force_z = 0.0;
        double pair_energy = 0.0;
        for (std::uint32_t k = a.offsets[i]; k < a.offsets[i + 1]; ++k) {
            const std::uint32_t j = a.neighbors[k];
            double dx = a.x[i] - a.x[j];
            double dy = a.y[i] - a.y[j];
            double dz = a.z[i] - a.z[j];
            dx -= a.lx * std::nearbyint(dx * a.inv_lx);
            dy -= a.ly * std::nearbyint(dy * a.inv_ly);
            dz -= a.lz * std::nearbyint(dz * a.inv_lz);
            const double r2 = dx * dx + dy * dy + dz * dz;
            if (!(r2 < a.attraction_cutoff2)) {
                continue;
            }
            const double inv_r2 = 1.0 / r2;
            const double s2 = a.sigma2 * inv_r2;
            const double s6 = s2 * s2 * s2;
            const double s12 = s6 * s6;
            const double lj = four_epsilon * (s12 - s6);
            const double lj_f_over_r = twentyfour_epsilon * (2.0 * s12 - s6) * inv_r2;
            const bool core = r2 < a.cutoff2;
            pair_energy += (core ? lj + core_offset : a.lambda * lj) - a.attraction_shift;
            const double f_over_r = core ? lj_f_over_r : a.lambda * lj_f_over_r;
            force_x += f_over_r * dx;
            force_y += f_over_r * dy;
            force_z += f_over_r * dz;
        }
        a.fx[i] = force_x;
        a.fy[i] = force_y;
        a.fz[i] = force_z;
        energy += 0.5 * pair_energy;
    }
    return energy;
}

}  // namespace mnemo::forces::kernels

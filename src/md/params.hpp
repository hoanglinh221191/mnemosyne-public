#pragma once

#include <optional>
#include <string_view>

namespace mnemo::md {

enum class Thermostat : unsigned char {
    kNone,      // Hamiltonian dynamics (velocity Verlet)
    kDpd,       // pair thermostat, momentum conserving
    kLangevin,  // per-bead friction against a fixed background: the control of the plan
};

// DPD weights inside the cutoff: w_R(r) = 1 (step) or 1 - r/rc (linear), and w_D = w_R^2.
// With the WCA-range cutoff the linear weight is nearly zero at the distances of a dense melt
// ((1 - 1.06/1.12)^2 ~ 0.003), hence the step default (as in Soddemann, Duenweg and Kremer 2003).
enum class DpdWeight : unsigned char { kStep, kLinear };

struct IntegratorParams {
    double dt = 0.005;  // tau0
    double kt = 1.0;    // epsilon
    double mass = 1.0;  // bead mass
    Thermostat thermostat = Thermostat::kDpd;
    double gamma = 1.0;  // DPD pair friction (m / tau0) or Langevin friction (1 / tau0)
    double dpd_cutoff = 1.1224620483093729814;  // sigma
    DpdWeight dpd_weight = DpdWeight::kStep;
    // Zone friction (md/thermostat.hpp): after the thermostat's O step, one more Langevin O step
    // of rate zone_gamma (1 / tau0) on the beads of one zone of a slab normal to z. A bead at distance s from the
    // slab's centre plane is in the core zone when s < zone_half - zone_depth and in the surface zone otherwise:
    // zone_half is the slab's half-thickness and zone_depth the depth below its surface where the zones meet
    // (sigma). The step leaves the Maxwell-Boltzmann distribution unchanged, so the equilibrium state too.
    // zone_gamma = 0 (the default) does nothing and draws no random number.
    double zone_gamma = 0.0;
    bool zone_surface = false;  // false: the core zone; true: the surface zone
    double zone_depth = 4.0;
    double zone_half = 0.0;
    // false: the slab above. true: a droplet; s is then the distance from its centre of mass, zone_half its radius.
    bool zone_sphere = false;
};

[[nodiscard]] std::string_view thermostat_name(Thermostat thermostat) noexcept;
[[nodiscard]] std::optional<Thermostat> parse_thermostat(std::string_view name) noexcept;
[[nodiscard]] std::string_view dpd_weight_name(DpdWeight weight) noexcept;
[[nodiscard]] std::optional<DpdWeight> parse_dpd_weight(std::string_view name) noexcept;

// Throws std::invalid_argument naming the first parameter out of range.
void validate(const IntegratorParams& params);

}  // namespace mnemo::md

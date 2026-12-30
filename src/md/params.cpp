#include "md/params.hpp"

#include <cmath>
#include <stdexcept>

namespace mnemo::md {

std::string_view thermostat_name(Thermostat thermostat) noexcept {
    switch (thermostat) {
    case Thermostat::kNone:
        return "none";
    case Thermostat::kDpd:
        return "dpd";
    case Thermostat::kLangevin:
        return "langevin";
    }
    return "unknown";
}

std::optional<Thermostat> parse_thermostat(std::string_view name) noexcept {
    for (const Thermostat thermostat : {Thermostat::kNone, Thermostat::kDpd, Thermostat::kLangevin}) {
        if (name == thermostat_name(thermostat)) {
            return thermostat;
        }
    }
    return std::nullopt;
}

std::string_view dpd_weight_name(DpdWeight weight) noexcept {
    return weight == DpdWeight::kStep ? "step" : "linear";
}

std::optional<DpdWeight> parse_dpd_weight(std::string_view name) noexcept {
    if (name == "step") {
        return DpdWeight::kStep;
    }
    if (name == "linear") {
        return DpdWeight::kLinear;
    }
    return std::nullopt;
}

void validate(const IntegratorParams& params) {
    const auto require = [](bool condition, const char* message) {
        if (!condition) {
            throw std::invalid_argument(message);
        }
    };
    require(params.dt > 0.0 && std::isfinite(params.dt), "the time step must be positive");
    require(params.kt > 0.0 && std::isfinite(params.kt), "k_B T must be positive");
    require(params.mass > 0.0 && std::isfinite(params.mass), "the bead mass must be positive");
    require(params.gamma >= 0.0 && std::isfinite(params.gamma), "the friction must be non-negative");
    require(params.dpd_cutoff > 0.0 && std::isfinite(params.dpd_cutoff), "the DPD cutoff must be positive");
    require(params.zone_gamma >= 0.0 && std::isfinite(params.zone_gamma), "the zone friction must be non-negative");
    if (params.zone_gamma > 0.0) {
        require(std::isfinite(params.zone_half) && std::isfinite(params.zone_depth) && params.zone_depth >= 0.0 &&
                    params.zone_half > params.zone_depth,
                "zone friction needs a half-thickness above the zone depth, and a non-negative depth");
    }
}

}  // namespace mnemo::md

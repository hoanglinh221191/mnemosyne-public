#include "stickers/params.hpp"

#include <cmath>
#include <stdexcept>

namespace mnemo::stickers {

void validate(const StickerParams& params) {
    const auto require = [](bool condition, const char* message) {
        if (!condition) {
            throw std::invalid_argument(message);
        }
    };
    const auto finite = [](double value) { return std::isfinite(value); };
    require(params.link_r0 > 0.0 && finite(params.link_r0), "R_link must be positive");
    require(params.link_flat >= 0.0 && params.link_flat < params.link_r0,
            "the flat part of the tether must end in [0, R_link)");
    require(params.link_nu > 0.0 && finite(params.link_nu), "the tether wall strength nu must be positive");
    require(finite(params.well_center), "the well centre must be finite");
    require(params.well_width > 0.0 && finite(params.well_width), "the well width must be positive");
    require(finite(params.eps_dd) && finite(params.eps_do) && finite(params.eps_oo),
            "the sticker energies must be finite");
    require(params.a0 >= 0.0 && params.a0 <= 1.0, "a0 must lie in [0, 1]");
    require(finite(params.g_bind) && finite(params.dg0) && finite(params.eps3) && finite(params.kappa_s),
            "g_bind, dg0, eps3 and kappa_s must be finite");
    require(params.delta >= 0.0 && finite(params.delta), "the sticker delta must be non-negative");
    require(params.bond_rate >= 0.0 && finite(params.bond_rate), "the bond rate must be non-negative");
    require(params.switch_rate >= 0.0 && finite(params.switch_rate), "the switch rate must be non-negative");
}

}  // namespace mnemo::stickers

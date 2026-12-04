#include "model/lattice_init.hpp"

#include <cmath>
#include <format>
#include <stdexcept>

#include "rng/pcg32.hpp"

namespace mnemo::model {
namespace {

constexpr std::uint64_t kLatticeStream = 0x6c61747469636521ULL;  // "lattice!"

}  // namespace

core::State make_lattice_state(const Topology& topology, double density, double jitter, std::uint64_t seed) {
    const std::size_t beads = topology.bead_count();
    const auto side = static_cast<std::size_t>(std::llround(std::cbrt(static_cast<double>(beads))));
    if (beads == 0 || side * side * side != beads) {
        throw std::invalid_argument(
            std::format("a lattice start needs a cubic bead count; {} beads is not n^3", beads));
    }
    if (!(density > 0.0) || !std::isfinite(density)) {
        throw std::invalid_argument("density must be positive");
    }
    const double spacing = std::cbrt(1.0 / density);
    if (!(jitter >= 0.0) || jitter >= 0.25 * spacing) {
        throw std::invalid_argument(
            std::format("jitter must lie in [0, {:.4f}), a quarter of the lattice spacing", 0.25 * spacing));
    }

    core::State state;
    state.box = core::Box::cubic(static_cast<double>(side) * spacing);
    state.resize(beads);
    rng::Pcg32 random(seed, kLatticeStream);
    const auto offset = [&random, jitter]() { return jitter * (2.0 * random.next_unit() - 1.0); };

    const std::size_t layer = side * side;
    for (std::size_t bead = 0; bead < beads; ++bead) {
        const std::size_t iz = bead / layer;
        std::size_t in_layer = bead % layer;
        if (iz % 2 == 1) {
            in_layer = layer - 1 - in_layer;
        }
        const std::size_t iy = in_layer / side;
        std::size_t ix = in_layer % side;
        if (iy % 2 == 1) {
            ix = side - 1 - ix;
        }
        state.x[bead] = (static_cast<double>(ix) + 0.5) * spacing + offset();
        state.y[bead] = (static_cast<double>(iy) + 0.5) * spacing + offset();
        state.z[bead] = (static_cast<double>(iz) + 0.5) * spacing + offset();
    }
    return state;
}

}  // namespace mnemo::model

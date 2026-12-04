#include "model/slab_init.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <stdexcept>

#include "rng/pcg32.hpp"

namespace mnemo::model {
namespace {

constexpr std::uint64_t kSlabStream = 0x736c616220737421ULL;  // "slab st!"

}  // namespace

core::State make_slab_state(const Topology& topology, const core::Box& box, double block_density, double jitter,
                            std::uint64_t seed) {
    const std::size_t beads = topology.bead_count();
    if (beads == 0) {
        throw std::invalid_argument("a slab start needs beads");
    }
    if (!(block_density > 0.0) || !std::isfinite(block_density)) {
        throw std::invalid_argument("the slab block density must be positive");
    }
    if (!(box.lx > 0.0) || !(box.ly > 0.0) || !(box.lz > 0.0)) {
        throw std::invalid_argument("a slab start needs a box");
    }

    // Whole rows across the cross-section at the spacing closest to the block's, then layers far enough apart
    // for the block density.
    const double spacing = std::cbrt(1.0 / block_density);
    const auto sites_along = [spacing](double edge) {
        return std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(edge / spacing)));
    };
    const std::size_t nx = sites_along(box.lx);
    const std::size_t ny = sites_along(box.ly);
    const double ax = box.lx / static_cast<double>(nx);
    const double ay = box.ly / static_cast<double>(ny);
    const double az = 1.0 / (block_density * ax * ay);
    const std::size_t layer = nx * ny;
    const std::size_t layers = (beads + layer - 1) / layer;
    const double thickness = static_cast<double>(layers) * az;
    if (thickness > box.lz * (1.0 + 1e-12)) {
        throw std::invalid_argument(std::format(
            "the slab block of {} beads at density {} takes {} layers, {:.4g} sigma, more than the box edge "
            "lz = {:.4g}: the block density must be at least that of the whole box",
            beads, block_density, layers, thickness, box.lz));
    }
    const double smallest = std::min({ax, ay, az});
    if (!(jitter >= 0.0) || jitter >= 0.25 * smallest) {
        throw std::invalid_argument(
            std::format("jitter must lie in [0, {:.4f}), a quarter of the smallest spacing of the slab block",
                        0.25 * smallest));
    }

    core::State state;
    state.box = box;
    state.resize(beads);
    rng::Pcg32 random(seed, kSlabStream);
    const auto offset = [&random, jitter]() { return jitter * (2.0 * random.next_unit() - 1.0); };
    const double bottom = 0.5 * (box.lz - thickness);
    for (std::size_t bead = 0; bead < beads; ++bead) {
        const std::size_t iz = bead / layer;
        std::size_t in_layer = bead % layer;
        if (iz % 2 == 1) {
            in_layer = layer - 1 - in_layer;
        }
        const std::size_t iy = in_layer / nx;
        std::size_t ix = in_layer % nx;
        if (iy % 2 == 1) {
            ix = nx - 1 - ix;
        }
        state.x[bead] = (static_cast<double>(ix) + 0.5) * ax + offset();
        state.y[bead] = (static_cast<double>(iy) + 0.5) * ay + offset();
        state.z[bead] = bottom + (static_cast<double>(iz) + 0.5) * az + offset();
    }
    return state;
}

}  // namespace mnemo::model

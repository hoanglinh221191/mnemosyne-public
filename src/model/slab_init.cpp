#include "model/slab_init.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "rng/pcg32.hpp"

namespace mnemo::model {
namespace {

constexpr std::uint64_t kSlabStream = 0x736c616220737421ULL;  // "slab st!"
constexpr std::uint64_t kDropStream = 0x64726f7020737421ULL;  // "drop st!"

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

core::State make_drop_state(const Topology& topology, const core::Box& box, double block_density, double jitter,
                            std::uint64_t seed) {
    const std::size_t beads = topology.bead_count();
    const std::size_t chains = topology.chain_count;
    if (beads == 0 || chains == 0) {
        throw std::invalid_argument("a drop start needs beads");
    }
    if (!(block_density > 0.0) || !std::isfinite(block_density)) {
        throw std::invalid_argument("the block density of the drop start must be positive");
    }
    if (!(box.lx > 0.0) || !(box.ly > 0.0) || !(box.lz > 0.0)) {
        throw std::invalid_argument("a drop start needs a box");
    }
    std::size_t longest = 0;
    for (std::size_t chain = 0; chain < chains; ++chain) {
        longest = std::max<std::size_t>(longest, topology.chain_begin[chain + 1] - topology.chain_begin[chain]);
    }
    auto side = static_cast<std::size_t>(std::llround(std::cbrt(static_cast<double>(longest))));
    while (side * side * side < longest) {
        ++side;
    }
    while (side > 1 && (side - 1) * (side - 1) * (side - 1) >= longest) {
        --side;
    }
    const std::size_t layer = side * side;
    const std::size_t layers = (longest + layer - 1) / layer;
    const double spacing =
        std::cbrt(static_cast<double>(longest) / (static_cast<double>(layer * layers) * block_density));
    if (!(jitter >= 0.0) || jitter >= 0.25 * spacing) {
        throw std::invalid_argument(std::format(
            "jitter must lie in [0, {:.4f}), a quarter of the spacing of the drop block", 0.25 * spacing));
    }

    // Cells (i, j, k), in sites [i s, (i + 1) s) x [j s, (j + 1) s) x [k l, (k + 1) l) from the centre of the
    // box; twice the distance of a cell's centre from it, squared and in sites, is a whole number.
    struct Cell {
        std::int64_t distance2;
        double draw;
        std::int64_t i, j, k;
    };
    const double radius_sites =
        std::cbrt(0.75 * static_cast<double>(chains * layer * layers) / std::numbers::pi);
    const auto reach_ij = static_cast<std::int64_t>(std::ceil(radius_sites / static_cast<double>(side))) + 2;
    const auto reach_k = static_cast<std::int64_t>(std::ceil(radius_sites / static_cast<double>(layers))) + 2;
    const auto s = static_cast<std::int64_t>(side);
    const auto l = static_cast<std::int64_t>(layers);
    rng::Pcg32 random(seed, kDropStream);
    std::vector<Cell> cells;
    cells.reserve(static_cast<std::size_t>(4 * reach_ij * reach_ij * 2 * reach_k));
    for (std::int64_t k = -reach_k; k < reach_k; ++k) {
        for (std::int64_t j = -reach_ij; j < reach_ij; ++j) {
            for (std::int64_t i = -reach_ij; i < reach_ij; ++i) {
                const std::int64_t x = (2 * i + 1) * s;
                const std::int64_t y = (2 * j + 1) * s;
                const std::int64_t z = (2 * k + 1) * l;
                cells.push_back({x * x + y * y + z * z, random.next_unit(), i, j, k});
            }
        }
    }
    if (cells.size() < chains) {
        throw std::logic_error("the drop start listed too few cells");
    }
    const auto nearer = [](const Cell& a, const Cell& b) {
        if (a.distance2 != b.distance2) {
            return a.distance2 < b.distance2;
        }
        if (a.draw != b.draw) {
            return a.draw < b.draw;
        }
        return a.k != b.k ? a.k < b.k : a.j != b.j ? a.j < b.j : a.i < b.i;
    };
    std::sort(cells.begin(), cells.end(), nearer);
    cells.resize(chains);
    // Every cell inside the sphere inscribed in the listed block was listed, so nothing nearer was left out.
    const std::int64_t listed = 2 * std::min(reach_ij * s, reach_k * l);
    if (cells.back().distance2 > listed * listed) {
        throw std::logic_error("the drop start listed too small a block of cells");
    }
    std::sort(cells.begin(), cells.end(), [](const Cell& a, const Cell& b) {
        return a.k != b.k ? a.k < b.k : a.j != b.j ? a.j < b.j : a.i < b.i;
    });
    std::int64_t reach_x = 0;
    std::int64_t reach_y = 0;
    std::int64_t reach_z = 0;
    for (const Cell& cell : cells) {
        reach_x = std::max({reach_x, -cell.i * s, (cell.i + 1) * s});
        reach_y = std::max({reach_y, -cell.j * s, (cell.j + 1) * s});
        reach_z = std::max({reach_z, -cell.k * l, (cell.k + 1) * l});
    }
    const double widest = static_cast<double>(std::max({reach_x, reach_y, reach_z})) * spacing + jitter;
    if (widest >= 0.5 * std::min({box.lx, box.ly, box.lz})) {
        throw std::invalid_argument(std::format(
            "the drop of {} beads at density {} reaches {:.4g} sigma from its centre, more than half the box: the "
            "block density must be well above the bead density of the whole box",
            beads, block_density, widest));
    }

    core::State state;
    state.box = box;
    state.resize(beads);
    const auto offset = [&random, jitter]() { return jitter * (2.0 * random.next_unit() - 1.0); };
    for (std::size_t chain = 0; chain < chains; ++chain) {
        const Cell& cell = cells[chain];
        const std::size_t first = topology.chain_begin[chain];
        const std::size_t length = topology.chain_begin[chain + 1] - first;
        for (std::size_t m = 0; m < length; ++m) {
            const std::size_t iz = m / layer;
            std::size_t in_layer = m % layer;
            if (iz % 2 == 1) {
                in_layer = layer - 1 - in_layer;
            }
            const std::size_t iy = in_layer / side;
            std::size_t ix = in_layer % side;
            if (iy % 2 == 1) {
                ix = side - 1 - ix;
            }
            const std::size_t bead = first + m;
            state.x[bead] = 0.5 * box.lx + (static_cast<double>(cell.i * s) + static_cast<double>(ix) + 0.5) * spacing + offset();
            state.y[bead] = 0.5 * box.ly + (static_cast<double>(cell.j * s) + static_cast<double>(iy) + 0.5) * spacing + offset();
            state.z[bead] = 0.5 * box.lz + (static_cast<double>(cell.k * l) + static_cast<double>(iz) + 0.5) * spacing + offset();
        }
    }
    return state;
}

}  // namespace mnemo::model

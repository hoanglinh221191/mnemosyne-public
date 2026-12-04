#include "forces/neighbor_list.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <format>
#include <limits>
#include <stdexcept>

namespace mnemo::forces {
namespace {

double distance2(const core::State& state, std::size_t i, std::size_t j) noexcept {
    const core::Box& box = state.box;
    const double dx = core::minimum_image(state.x[i] - state.x[j], box.lx, box.inv_lx);
    const double dy = core::minimum_image(state.y[i] - state.y[j], box.ly, box.inv_ly);
    const double dz = core::minimum_image(state.z[i] - state.z[j], box.lz, box.inv_lz);
    return dx * dx + dy * dy + dz * dz;
}

struct CellGrid {
    std::size_t nx = 0;
    std::size_t ny = 0;
    std::size_t nz = 0;
};

// Cells of edge at least `radius` along each axis, made coarser while the grid would hold more than
// max(27, 2 N) cells (and never more than 32-bit indices allow). A dilute or huge box then gets a grid of
// the order of the bead count instead of one that overflows or wastes memory; coarser cells only add
// candidate pairs, so the list is the same. Counts are kept in double until they are known to be small.
CellGrid plan_cell_grid(const core::Box& box, double radius, std::size_t beads) noexcept {
    std::array<double, 3> cells{std::floor(box.lx / radius), std::floor(box.ly / radius),
                                std::floor(box.lz / radius)};
    const double limit = std::min(std::max(27.0, 2.0 * static_cast<double>(beads)),
                                  static_cast<double>(std::numeric_limits<std::int32_t>::max()));
    while (cells[0] * cells[1] * cells[2] > limit) {
        double& largest = *std::max_element(cells.begin(), cells.end());
        if (largest <= 3.0) {
            break;
        }
        largest = std::max(3.0, std::floor(0.5 * largest));
    }
    return {static_cast<std::size_t>(cells[0]), static_cast<std::size_t>(cells[1]),
            static_cast<std::size_t>(cells[2])};
}

// Cell index along one axis of a coordinate wrapped into [0, edge).
std::size_t cell_of(double coordinate, double edge, double inverse_edge, std::size_t cells) noexcept {
    const double wrapped = coordinate - edge * std::floor(coordinate * inverse_edge);
    if (!(wrapped > 0.0)) {
        return 0;
    }
    const auto cell = static_cast<std::size_t>(wrapped * inverse_edge * static_cast<double>(cells));
    return std::min(cell, cells - 1);
}

std::uint32_t checked_index(std::size_t value) {
    if (value > std::numeric_limits<std::uint32_t>::max()) {
        throw std::length_error("neighbour list exceeds 32-bit indices");
    }
    return static_cast<std::uint32_t>(value);
}

}  // namespace

NeighborList::NeighborList(double cutoff, double skin) : cutoff_(cutoff), skin_(skin) {
    if (!(cutoff > 0.0) || !std::isfinite(cutoff)) {
        throw std::invalid_argument("neighbour-list cutoff must be positive");
    }
    if (!(skin >= 0.0) || !std::isfinite(skin)) {
        throw std::invalid_argument("neighbour-list skin must be non-negative");
    }
}

bool NeighborList::needs_rebuild(const core::State& state) const noexcept {
    if (build_count_ == 0 || state.size() != reference_x_.size() || !(state.box == reference_box_)) {
        return true;
    }
    const double limit2 = 0.25 * skin_ * skin_;
    for (std::size_t i = 0; i < state.size(); ++i) {
        const double dx = state.x[i] - reference_x_[i];
        const double dy = state.y[i] - reference_y_[i];
        const double dz = state.z[i] - reference_z_[i];
        if (dx * dx + dy * dy + dz * dz > limit2) {
            return true;
        }
    }
    return false;
}

void NeighborList::build(const core::State& state, Method method) {
    const std::size_t beads = state.size();
    if (beads > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max())) {
        throw std::length_error("too many beads for 32-bit neighbour indices");
    }
    const double radius = cutoff_ + skin_;
    const CellGrid grid = plan_cell_grid(state.box, radius, beads);
    const std::size_t nx = grid.nx;
    const std::size_t ny = grid.ny;
    const std::size_t nz = grid.nz;
    const bool cells_fit = nx >= 3 && ny >= 3 && nz >= 3;
    if (method == Method::kCells && !cells_fit) {
        throw std::invalid_argument(std::format(
            "box {:.4g} x {:.4g} x {:.4g} is too small for a cell list: it needs 3 cells of {:.4g} per axis",
            state.box.lx, state.box.ly, state.box.lz, radius));
    }
    const bool use_cells = method == Method::kCells || (method == Method::kAuto && cells_fit);

    offsets_.assign(beads + 1, 0);
    neighbors_.clear();
    if (use_cells) {
        build_with_cells(state, nx, ny, nz);
    } else {
        build_all_pairs(state);
    }
    reference_x_.assign(state.x.begin(), state.x.end());
    reference_y_.assign(state.y.begin(), state.y.end());
    reference_z_.assign(state.z.begin(), state.z.end());
    reference_box_ = state.box;
    ++build_count_;
    last_method_ = use_cells ? Method::kCells : Method::kAllPairs;
}

void NeighborList::build_all_pairs(const core::State& state) {
    const std::size_t beads = state.size();
    const double radius2 = (cutoff_ + skin_) * (cutoff_ + skin_);
    for (std::size_t i = 0; i < beads; ++i) {
        offsets_[i] = checked_index(neighbors_.size());
        for (std::size_t j = 0; j < beads; ++j) {
            if (j != i && distance2(state, i, j) < radius2) {
                neighbors_.push_back(static_cast<std::uint32_t>(j));
            }
        }
    }
    offsets_[beads] = checked_index(neighbors_.size());
}

void NeighborList::build_with_cells(const core::State& state, std::size_t nx, std::size_t ny, std::size_t nz) {
    const std::size_t beads = state.size();
    const core::Box& box = state.box;
    const double radius2 = (cutoff_ + skin_) * (cutoff_ + skin_);
    const std::size_t cells = nx * ny * nz;

    // Counting sort of the beads by cell; beads keep increasing index order inside a cell.
    bead_cell_.resize(beads);
    cell_start_.assign(cells + 1, 0);
    for (std::size_t i = 0; i < beads; ++i) {
        const std::size_t cx = cell_of(state.x[i], box.lx, box.inv_lx, nx);
        const std::size_t cy = cell_of(state.y[i], box.ly, box.inv_ly, ny);
        const std::size_t cz = cell_of(state.z[i], box.lz, box.inv_lz, nz);
        const std::size_t cell = (cz * ny + cy) * nx + cx;
        bead_cell_[i] = static_cast<std::uint32_t>(cell);
        ++cell_start_[cell + 1];
    }
    for (std::size_t cell = 0; cell < cells; ++cell) {
        cell_start_[cell + 1] += cell_start_[cell];
    }
    cell_fill_.assign(cell_start_.begin(), cell_start_.end() - 1);
    cell_beads_.resize(beads);
    for (std::size_t i = 0; i < beads; ++i) {
        cell_beads_[cell_fill_[bead_cell_[i]]++] = static_cast<std::uint32_t>(i);
    }

    // At least 3 cells per axis, so the 27 cells around a bead are distinct.
    for (std::size_t i = 0; i < beads; ++i) {
        const std::size_t first = neighbors_.size();
        offsets_[i] = checked_index(first);
        const std::size_t cell = bead_cell_[i];
        const std::size_t cx = cell % nx;
        const std::size_t cy = (cell / nx) % ny;
        const std::size_t cz = cell / (nx * ny);
        for (std::size_t step_z = 0; step_z < 3; ++step_z) {
            const std::size_t gz = (cz + nz + step_z - 1) % nz;
            for (std::size_t step_y = 0; step_y < 3; ++step_y) {
                const std::size_t gy = (cy + ny + step_y - 1) % ny;
                for (std::size_t step_x = 0; step_x < 3; ++step_x) {
                    const std::size_t gx = (cx + nx + step_x - 1) % nx;
                    const std::size_t other = (gz * ny + gy) * nx + gx;
                    for (std::uint32_t k = cell_start_[other]; k < cell_start_[other + 1]; ++k) {
                        const std::uint32_t j = cell_beads_[k];
                        if (j != i && distance2(state, i, j) < radius2) {
                            neighbors_.push_back(j);
                        }
                    }
                }
            }
        }
        std::sort(neighbors_.begin() + static_cast<std::ptrdiff_t>(first), neighbors_.end());
    }
    offsets_[beads] = checked_index(neighbors_.size());
}

}  // namespace mnemo::forces

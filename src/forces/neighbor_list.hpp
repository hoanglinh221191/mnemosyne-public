#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "core/state.hpp"

namespace mnemo::forces {

// Full Verlet list: bead j is listed for bead i, and i for j, when their minimum-image distance is
// below cutoff + skin. Each bead's neighbours are sorted by index, so the list, and the order in which
// a kernel adds up a bead's pair forces, depend on the positions alone.
class NeighborList {
public:
    enum class Method { kAuto, kCells, kAllPairs };

    NeighborList(double cutoff, double skin);

    // True before the first build, after a change of bead count or box, and once some bead has moved
    // more than skin / 2 since the last build (a pair could then be inside the cutoff but unlisted).
    [[nodiscard]] bool needs_rebuild(const core::State& state) const noexcept;

    // kAuto uses a cell list when the box holds at least 3 cells of edge cutoff + skin along every
    // axis, and checks all pairs otherwise. kCells throws std::invalid_argument when it cannot. In a
    // dilute or huge box the cells are made larger, so that the grid holds at most max(27, 2N) cells.
    void build(const core::State& state, Method method = Method::kAuto);

    [[nodiscard]] double cutoff() const noexcept { return cutoff_; }
    [[nodiscard]] double skin() const noexcept { return skin_; }
    // Neighbours of bead i are neighbors()[offsets()[i]] .. neighbors()[offsets()[i + 1] - 1].
    [[nodiscard]] const std::vector<std::uint32_t>& offsets() const noexcept { return offsets_; }
    [[nodiscard]] const std::vector<std::uint32_t>& neighbors() const noexcept { return neighbors_; }
    [[nodiscard]] std::size_t build_count() const noexcept { return build_count_; }
    [[nodiscard]] Method last_method() const noexcept { return last_method_; }

    // Positions and box of the last build, which needs_rebuild() measures against.
    [[nodiscard]] const std::vector<double>& reference_x() const noexcept { return reference_x_; }
    [[nodiscard]] const std::vector<double>& reference_y() const noexcept { return reference_y_; }
    [[nodiscard]] const std::vector<double>& reference_z() const noexcept { return reference_z_; }
    [[nodiscard]] const core::Box& reference_box() const noexcept { return reference_box_; }

private:
    void build_all_pairs(const core::State& state);
    void build_with_cells(const core::State& state, std::size_t nx, std::size_t ny, std::size_t nz);

    double cutoff_;
    double skin_;
    std::vector<std::uint32_t> offsets_;
    std::vector<std::uint32_t> neighbors_;
    std::vector<double> reference_x_;
    std::vector<double> reference_y_;
    std::vector<double> reference_z_;
    core::Box reference_box_{};
    std::size_t build_count_ = 0;
    Method last_method_ = Method::kAuto;
    // Cell-list scratch, kept between builds.
    std::vector<std::uint32_t> bead_cell_;
    std::vector<std::uint32_t> cell_start_;
    std::vector<std::uint32_t> cell_fill_;
    std::vector<std::uint32_t> cell_beads_;
};

}  // namespace mnemo::forces

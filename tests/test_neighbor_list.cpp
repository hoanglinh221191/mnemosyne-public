#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "core/state.hpp"
#include "forces/neighbor_list.hpp"
#include "model/lattice_init.hpp"
#include "model/topology.hpp"
#include "rng/pcg32.hpp"
#include "test_framework.hpp"

namespace mnemo {
namespace {

constexpr double kCutoff = 1.1224620483093729814;
constexpr double kSkin = 0.3;

core::State dense_state(std::size_t chains, double jitter) {
    return model::make_lattice_state(model::make_uniform_topology(chains, {32, 4, 4}), 0.85, jitter, 11);
}

bool listed(const forces::NeighborList& list, std::size_t i, std::size_t j) {
    for (std::uint32_t k = list.offsets()[i]; k < list.offsets()[i + 1]; ++k) {
        if (list.neighbors()[k] == j) {
            return true;
        }
    }
    return false;
}

}  // namespace

MNEMO_TEST(cell_list_matches_all_pairs) {
    const core::State state = dense_state(16, 0.2);  // 512 beads, box 8.44: 5 cells per axis
    forces::NeighborList cells(kCutoff, kSkin);
    forces::NeighborList all_pairs(kCutoff, kSkin);
    cells.build(state, forces::NeighborList::Method::kCells);
    all_pairs.build(state, forces::NeighborList::Method::kAllPairs);
    CHECK(cells.last_method() == forces::NeighborList::Method::kCells);
    CHECK(cells.offsets() == all_pairs.offsets());
    CHECK(cells.neighbors() == all_pairs.neighbors());
    CHECK(!cells.neighbors().empty());
}

MNEMO_TEST(neighbor_list_is_symmetric_and_complete) {
    const core::State state = dense_state(16, 0.2);
    forces::NeighborList list(kCutoff, kSkin);
    list.build(state);
    const double radius2 = (kCutoff + kSkin) * (kCutoff + kSkin);
    const core::Box& box = state.box;
    for (std::size_t i = 0; i < state.size(); ++i) {
        for (std::size_t j = i + 1; j < state.size(); ++j) {
            const double dx = core::minimum_image(state.x[i] - state.x[j], box.lx, box.inv_lx);
            const double dy = core::minimum_image(state.y[i] - state.y[j], box.ly, box.inv_ly);
            const double dz = core::minimum_image(state.z[i] - state.z[j], box.lz, box.inv_lz);
            const bool near = dx * dx + dy * dy + dz * dz < radius2;
            CHECK(listed(list, i, j) == near);
            CHECK(listed(list, j, i) == near);
        }
    }
}

MNEMO_TEST(neighbor_list_rebuilds_after_half_a_skin) {
    core::State state = dense_state(16, 0.1);
    forces::NeighborList list(kCutoff, kSkin);
    CHECK(list.needs_rebuild(state));
    list.build(state);
    CHECK(!list.needs_rebuild(state));
    state.x[17] += 0.149;
    CHECK(!list.needs_rebuild(state));
    state.x[17] += 0.002;
    CHECK(list.needs_rebuild(state));
    list.build(state);
    CHECK(!list.needs_rebuild(state));
    state.box = core::Box::cubic(state.box.lx * 1.01);
    CHECK(list.needs_rebuild(state));
}

MNEMO_TEST(huge_box_keeps_a_bounded_cell_grid) {
    // 2^22 cells of edge 1 per axis would wrap a 64-bit cell count to zero (review finding F2).
    core::State state;
    state.box = core::Box::cubic(static_cast<double>(std::size_t{1} << 22));
    state.resize(3);
    state.x = {0.5, 1.2, 1000.0};
    state.y = {0.5, 0.5, 1000.0};
    state.z = {0.5, 0.5, 1000.0};
    forces::NeighborList cells(1.0, 0.0);
    forces::NeighborList all_pairs(1.0, 0.0);
    cells.build(state, forces::NeighborList::Method::kCells);
    all_pairs.build(state, forces::NeighborList::Method::kAllPairs);
    CHECK(cells.neighbors() == (std::vector<std::uint32_t>{1, 0}));
    CHECK(cells.offsets() == all_pairs.offsets());
    CHECK(cells.neighbors() == all_pairs.neighbors());
}

MNEMO_TEST(dilute_box_cell_list_matches_all_pairs) {
    // 64 beads in a box of edge 60: 42^3 cells shrink to a coarser grid, and the list must not change.
    rng::Pcg32 random(5, 9);
    core::State state;
    state.box = core::Box::orthorhombic(60.0, 45.0, 75.0);
    state.resize(64);
    for (std::size_t i = 0; i < state.size(); ++i) {
        // Clusters of four beads, so that some pairs are inside the cutoff.
        const std::size_t cluster = i / 4;
        state.x[i] = 7.0 * static_cast<double>(cluster % 8) + random.next_unit();
        state.y[i] = 9.0 * static_cast<double>(cluster / 8) + random.next_unit();
        state.z[i] = 75.0 * random.next_unit() * 0.01 + 3.0 * static_cast<double>(cluster % 3);
    }
    forces::NeighborList cells(kCutoff, kSkin);
    forces::NeighborList all_pairs(kCutoff, kSkin);
    cells.build(state, forces::NeighborList::Method::kCells);
    all_pairs.build(state, forces::NeighborList::Method::kAllPairs);
    CHECK(!cells.neighbors().empty());
    CHECK(cells.offsets() == all_pairs.offsets());
    CHECK(cells.neighbors() == all_pairs.neighbors());
}

MNEMO_TEST(small_box_uses_all_pairs) {
    const core::State state = dense_state(2, 0.1);  // 64 beads, box 4.22: fewer than 3 cells per axis
    forces::NeighborList list(kCutoff, kSkin);
    list.build(state);
    CHECK(list.last_method() == forces::NeighborList::Method::kAllPairs);
    CHECK_THROWS(list.build(state, forces::NeighborList::Method::kCells), std::invalid_argument);
}

}  // namespace mnemo

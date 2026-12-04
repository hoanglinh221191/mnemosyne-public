#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <format>
#include <stdexcept>
#include <utility>
#include <vector>

#include "core/state.hpp"
#include "model/gas_init.hpp"
#include "model/lattice_init.hpp"
#include "model/topology.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"

namespace mnemo {

MNEMO_TEST(topology_places_motifs_evenly) {
    // 32 beads, 4 motifs of 4: 16 spacer beads in 5 gaps of 3, 3, 3, 3, 4.
    const model::Topology topology = model::make_uniform_topology(2, {32, 4, 4});
    CHECK(topology.bead_count() == 64);
    CHECK(topology.motif_count() == 8);
    CHECK(topology.chain_begin == (std::vector<std::uint32_t>{0, 32, 64}));
    const std::vector<std::uint32_t> first{3, 10, 17, 24, 35, 42, 49, 56};
    const std::vector<std::uint32_t> sticker{5, 12, 19, 26, 37, 44, 51, 58};
    CHECK(topology.motif_first == first);
    CHECK(topology.motif_sticker == sticker);
    CHECK(topology.motif_last[0] == 6);
    CHECK(topology.motif_chain[4] == 1);
    CHECK(topology.bead_motif[2] == -1);
    CHECK(topology.bead_motif[3] == 0);
    CHECK(topology.bead_motif[6] == 0);
    CHECK(topology.bead_motif[7] == -1);
    CHECK(topology.bead_motif[27] == 3);
    CHECK(topology.bead_motif[28] == -1);
}

MNEMO_TEST(topology_rejects_specs_that_do_not_fit) {
    CHECK_THROWS((void)model::make_uniform_topology(0, {32, 4, 4}), std::invalid_argument);
    CHECK_THROWS((void)model::make_uniform_topology(1, {2, 0, 4}), std::invalid_argument);
    CHECK_THROWS((void)model::make_uniform_topology(1, {32, 9, 4}), std::invalid_argument);
    CHECK_THROWS((void)model::make_uniform_topology(1, {32, 2, 1}), std::invalid_argument);
}

MNEMO_TEST(lattice_start_has_the_density_and_short_bonds) {
    const model::Topology topology = model::make_uniform_topology(128, {32, 4, 4});
    const double density = 0.85;
    const double jitter = 0.05;
    const core::State state = model::make_lattice_state(topology, density, jitter, 7);
    CHECK_NEAR(static_cast<double>(state.size()) / state.box.volume(), density, 1e-12);
    const double spacing = std::cbrt(1.0 / density);
    const double worst_shift = 2.0 * std::sqrt(3.0) * jitter;
    for (std::size_t chain = 0; chain < topology.chain_count; ++chain) {
        for (std::size_t i = topology.chain_begin[chain]; i + 1 < topology.chain_begin[chain + 1]; ++i) {
            const double dx = state.x[i + 1] - state.x[i];
            const double dy = state.y[i + 1] - state.y[i];
            const double dz = state.z[i + 1] - state.z[i];
            const double length = std::sqrt(dx * dx + dy * dy + dz * dz);
            CHECK(std::abs(length - spacing) <= worst_shift);
        }
    }
    CHECK_THROWS((void)model::make_lattice_state(model::make_uniform_topology(3, {32, 4, 4}), density, jitter, 7),
                 std::invalid_argument);
}

MNEMO_TEST(gas_start_grows_self_avoiding_chains_at_any_bead_count) {
    // 60 chains of 7 beads (420 beads, not a cube) at density 0.02, then 300 chains at 0.3. Every bond is
    // 0.97, no bond turns back past cos = -0.3, and no unbonded pair is closer than 0.9 by the minimum image.
    for (const auto& [chains, density] : {std::pair{60, 0.02}, std::pair{300, 0.3}}) {
        const model::Topology topology = model::make_uniform_topology(static_cast<std::size_t>(chains), {7, 1, 4});
        const core::State state = model::make_gas_state(topology, density, 5);
        CHECK_NEAR(static_cast<double>(state.size()) / state.box.volume(), density, 1e-12);
        const core::Box& box = state.box;
        const auto separation = [&](std::size_t a, std::size_t b) {
            return std::array<double, 3>{core::minimum_image(state.x[a] - state.x[b], box.lx, box.inv_lx),
                                         core::minimum_image(state.y[a] - state.y[b], box.ly, box.inv_ly),
                                         core::minimum_image(state.z[a] - state.z[b], box.lz, box.inv_lz)};
        };
        double worst_bond = 0.0;
        double lowest_cosine = 1.0;
        double closest = 1e300;
        std::vector<std::size_t> chain_of(state.size());
        for (std::size_t chain = 0; chain < topology.chain_count; ++chain) {
            const std::size_t first = topology.chain_begin[chain];
            const std::size_t last = topology.chain_begin[chain + 1];
            std::fill(chain_of.begin() + static_cast<std::ptrdiff_t>(first),
                      chain_of.begin() + static_cast<std::ptrdiff_t>(last), chain);
            for (std::size_t i = first; i + 1 < last; ++i) {
                // Unwrapped positions: a bond is the plain difference, never an image.
                const double dx = state.x[i + 1] - state.x[i];
                const double dy = state.y[i + 1] - state.y[i];
                const double dz = state.z[i + 1] - state.z[i];
                worst_bond = test::worst_of(worst_bond, std::abs(std::sqrt(dx * dx + dy * dy + dz * dz) - 0.97));
                if (i + 2 < last) {
                    const double cosine = (dx * (state.x[i + 2] - state.x[i + 1]) +
                                           dy * (state.y[i + 2] - state.y[i + 1]) +
                                           dz * (state.z[i + 2] - state.z[i + 1])) /
                                          (0.97 * 0.97);
                    lowest_cosine = std::min(lowest_cosine, cosine);
                }
            }
        }
        for (std::size_t a = 0; a < state.size(); ++a) {
            for (std::size_t b = a + 1; b < state.size(); ++b) {
                if (b != a + 1 || chain_of[a] != chain_of[b]) {
                    const auto d = separation(a, b);
                    closest = std::min(closest, std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]));
                }
            }
        }
        test::note(std::format("{} beads at density {}: bond error {:.1e}, lowest cosine {:.3f}, closest {:.3f}",
                               state.size(), density, worst_bond, lowest_cosine, closest));
        CHECK(worst_bond < 1e-12);
        CHECK(lowest_cosine >= -0.3 - 1e-12);
        CHECK(closest >= 0.9);
    }
    const model::Topology topology = model::make_uniform_topology(60, {7, 1, 4});
    const core::State one = model::make_gas_state(topology, 0.02, 5);
    CHECK(one.x == model::make_gas_state(topology, 0.02, 5).x);
    CHECK(one.x != model::make_gas_state(topology, 0.02, 6).x);
}

MNEMO_TEST(gas_start_refuses_a_melt_and_a_bad_density) {
    // Random sequential placement jams far below a melt; the lattice start is the one for that.
    CHECK_THROWS((void)model::make_gas_state(model::make_uniform_topology(64, {32, 4, 4}), 0.85, 1),
                 std::runtime_error);
    CHECK_THROWS((void)model::make_gas_state(model::make_uniform_topology(2, {8, 1, 4}), 0.0, 1),
                 std::invalid_argument);
}

}  // namespace mnemo

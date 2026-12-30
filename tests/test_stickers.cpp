#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <format>
#include <numbers>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "core/state.hpp"
#include "exec/executor.hpp"
#include "forces/force_field.hpp"
#include "md/integrator.hpp"
#include "md/velocities.hpp"
#include "model/lattice_init.hpp"
#include "model/topology.hpp"
#include "rng/pcg32.hpp"
#include "simd/isa.hpp"
#include "stickers/graph.hpp"
#include "stickers/model.hpp"
#include "stickers/reactions.hpp"
#include "stickers/terms.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"

namespace mnemo {
namespace {

using Point = std::array<double, 3>;

Point normalized(Point v) {
    const double length = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    return {v[0] / length, v[1] / length, v[2] / length};
}

void place(core::State& state, std::size_t bead, Point p) {
    state.x[bead] = p[0];
    state.y[bead] = p[1];
    state.z[bead] = p[2];
}

Point position(const core::State& state, std::size_t bead) { return {state.x[bead], state.y[bead], state.z[bead]}; }

Point step_from(Point p, Point direction, double length) {
    return {p[0] + length * direction[0], p[1] + length * direction[1], p[2] + length * direction[2]};
}

struct Frozen {
    model::Topology topology;
    core::State state;
};

// Chains of 8 beads laid side by side along x, 1.05 apart in y, each with one 4-bead motif (beads 2-5,
// sticker at bead 4); a little jitter breaks the symmetries. Neighbouring stickers sit about 1.05 apart,
// next-but-one about 2.1 (beyond R_link).
Frozen ladder(std::size_t chains, std::uint64_t seed) {
    Frozen frozen{model::make_uniform_topology(chains, {8, 1, 4}), {}};
    frozen.state.box = core::Box::cubic(30.0);
    frozen.state.resize(chains * 8);
    rng::Pcg32 random(seed, 3);
    const auto jitter = [&random] { return 0.08 * (2.0 * random.next_unit() - 1.0); };
    for (std::size_t c = 0; c < chains; ++c) {
        for (std::size_t i = 0; i < 8; ++i) {
            place(frozen.state, 8 * c + i,
                  {5.0 + 0.97 * static_cast<double>(i) + jitter(), 5.0 + 1.05 * static_cast<double>(c) + jitter(),
                   5.0 + jitter()});
        }
    }
    return frozen;
}

// Five 4-bead chains with a 2-bead motif each (beads 1-2, sticker at bead 2). The stickers sit on a
// pentagon of radius 0.6 (sides 0.71, diagonals 1.14: every pair can link), the motif directions point
// different ways, and the frozen positions make every graph and state reachable for the exact tests.
Frozen pentad() {
    Frozen frozen{model::make_uniform_topology(5, {4, 1, 2}), {}};
    frozen.state.box = core::Box::cubic(20.0);
    frozen.state.resize(20);
    for (std::size_t c = 0; c < 5; ++c) {
        const double angle = 2.0 * std::numbers::pi * static_cast<double>(c) / 5.0;
        const auto k = static_cast<double>(c);
        const Point sticker{10.0 + 0.6 * std::cos(angle), 10.0 + 0.6 * std::sin(angle), 10.0 + 0.05 * k};
        const Point motif_axis = normalized({std::cos(angle + 0.7 * k), std::sin(angle + 0.3 * k), 0.4 + 0.15 * k});
        const Point back = normalized({0.3 - 0.1 * k, 1.0, 0.2 * k});
        const Point ahead = normalized({1.0, 0.2 * k - 0.3, 0.5});
        const Point first = step_from(sticker, motif_axis, -0.97);
        place(frozen.state, 4 * c + 2, sticker);
        place(frozen.state, 4 * c + 1, first);
        place(frozen.state, 4 * c + 0, step_from(first, back, -0.97));
        place(frozen.state, 4 * c + 3, step_from(sticker, ahead, 0.97));
    }
    return frozen;
}

stickers::StickerParams pentad_params() {
    stickers::StickerParams params;
    // The pentagon's sides (0.71-0.73) on the tether's flat part, its diagonals (1.14-1.15) on the wall at
    // about 1.9; with g_bind an edge costs about what the FENE tether at link_k = 2 charged, which keeps
    // every class of states visited often enough for the sampling test.
    params.link_flat = 0.75;
    params.link_nu = 6.0;
    params.link_r0 = 1.5;
    params.well_center = 1.0;
    params.well_width = 0.3;
    params.eps_dd = 1.0;
    params.eps_do = 1.2;
    params.eps_oo = 2.0;
    params.a0 = 0.3;
    params.g_bind = 0.87;
    params.dg0 = 0.7;
    params.eps3 = 0.5;
    params.kappa_s = 0.6;
    params.bond_rate = 0.5;
    params.switch_rate = 0.5;
    return params;
}

constexpr forces::BendParams kPentadBend{.kappa_spacer = 0.0, .kappa_d = 0.3, .kappa_o = 0.8, .delta = 0.1};

// H at fixed positions up to a constant: the sticker terms and the motifs' state-dependent bending.
double reaction_hamiltonian(const Frozen& frozen, const stickers::StickerModel& model,
                            const stickers::StickerState& state, const forces::BendParams& bend) {
    double energy = model.energy(frozen.state, state).total();
    for (std::uint32_t a = 0; a < state.z.size(); ++a) {
        const double shape = stickers::motif_bend_shape(frozen.topology, frozen.state, bend.delta, a);
        energy += (state.z[a] != 0 ? bend.kappa_o : bend.kappa_d) * shape;
    }
    return energy;
}

struct PairList {
    std::vector<std::array<std::uint32_t, 2>> pairs;
};

PairList all_pairs(std::uint32_t motifs) {
    PairList list;
    for (std::uint32_t a = 0; a < motifs; ++a) {
        for (std::uint32_t b = a + 1; b < motifs; ++b) {
            list.pairs.push_back({a, b});
        }
    }
    return list;
}

// Every graph with degree at most 2 on the pentad's motifs, as edge masks over all_pairs(5).
std::vector<std::uint32_t> valence_two_masks(const PairList& list) {
    std::vector<std::uint32_t> masks;
    for (std::uint32_t mask = 0; mask < (1U << list.pairs.size()); ++mask) {
        stickers::StickerGraph graph(5);
        bool valid = true;
        for (std::size_t k = 0; k < list.pairs.size() && valid; ++k) {
            if ((mask >> k) & 1U) {
                valid = graph.can_link(list.pairs[k][0], list.pairs[k][1]);
                if (valid) {
                    graph.link(list.pairs[k][0], list.pairs[k][1]);
                }
            }
        }
        if (valid) {
            masks.push_back(mask);
        }
    }
    return masks;
}

stickers::StickerState state_from(const PairList& list, std::uint32_t mask, std::uint32_t z_bits) {
    stickers::StickerState state = stickers::make_sticker_state(5);
    for (std::size_t k = 0; k < list.pairs.size(); ++k) {
        if ((mask >> k) & 1U) {
            state.graph.link(list.pairs[k][0], list.pairs[k][1]);
        }
    }
    for (std::uint32_t a = 0; a < 5; ++a) {
        state.z[a] = static_cast<std::uint8_t>((z_bits >> a) & 1U);
    }
    return state;
}

std::uint32_t mask_of(const PairList& list, const stickers::StickerGraph& graph) {
    std::uint32_t mask = 0;
    for (std::size_t k = 0; k < list.pairs.size(); ++k) {
        if (graph.has_edge(list.pairs[k][0], list.pairs[k][1])) {
            mask |= 1U << k;
        }
    }
    return mask;
}

std::uint32_t z_bits_of(const stickers::StickerState& state) {
    std::uint32_t bits = 0;
    for (std::uint32_t a = 0; a < state.z.size(); ++a) {
        bits |= static_cast<std::uint32_t>(state.z[a] != 0) << a;
    }
    return bits;
}

// Sticker forces against central differences of the sticker energy, at fixed graph and states.
void check_sticker_finite_differences(const Frozen& frozen, const stickers::StickerParams& params,
                                      const stickers::StickerState& state) {
    const stickers::StickerModel model(frozen.topology, params, forces::BendParams{});
    core::State analytic = frozen.state;
    analytic.zero_forces();
    (void)model.add_forces(analytic, state);
    constexpr double h = 1e-5;
    double worst = 0.0;
    double largest = 0.0;
    for (std::size_t bead = 0; bead < frozen.state.size(); ++bead) {
        for (int axis = 0; axis < 3; ++axis) {
            core::State probe = frozen.state;
            test::coordinate(probe, bead, axis) += h;
            const double up = model.energy(probe, state).total();
            test::coordinate(probe, bead, axis) -= 2.0 * h;
            const double down = model.energy(probe, state).total();
            const double numeric = -(up - down) / (2.0 * h);
            const double exact = test::force(analytic, bead, axis);
            worst = test::worst_of(worst, std::abs(numeric - exact) / (1.0 + std::abs(exact)));
            largest = test::worst_of(largest, std::abs(exact));
        }
    }
    test::note(std::format("largest |F| {:.3g}, worst |dF| / (1 + |F|) {:.2e}", largest, worst));
    CHECK(largest > 0.0);
    CHECK(worst < 1e-6);
}

}  // namespace

MNEMO_TEST(sticker_graph_keeps_two_sorted_slots) {
    stickers::StickerGraph graph(4);
    graph.link(2, 0);
    graph.link(0, 1);
    CHECK((graph.partners(0) == std::array<std::uint32_t, 2>{1, 2}));
    CHECK(graph.degree(0) == 2);
    CHECK(!graph.can_link(0, 3));
    CHECK(!graph.can_link(1, 1));
    CHECK(!graph.can_link(0, 1));
    CHECK_THROWS(graph.link(0, 3), std::logic_error);
    CHECK_THROWS(graph.unlink(2, 3), std::logic_error);
    graph.unlink(0, 1);
    CHECK((graph.partners(0) == std::array<std::uint32_t, 2>{2, stickers::kNoMotif}));
    CHECK(graph.edge_count() == 1);
    CHECK(graph.check().empty());

    // The same edges made in another order give the same slots.
    stickers::StickerGraph other(4);
    other.link(0, 2);
    CHECK((other.partners(0) == graph.partners(0)));
    CHECK((other.partners(2) == graph.partners(2)));
}

MNEMO_TEST(valence_two_graphs_on_five_motifs_number_253) {
    CHECK(valence_two_masks(all_pairs(5)).size() == 253);
}

MNEMO_TEST(single_edge_follows_its_formula) {
    const Frozen frozen = ladder(2, 4);
    stickers::StickerParams params;
    params.link_flat = 0.6;  // so that the stickers, about 1.05 apart, sit on the tether's wall
    const stickers::StickerModel model(frozen.topology, params, forces::BendParams{});
    const auto reg = [&params](Point v) {
        const double s = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2] + params.delta * params.delta);
        return Point{v[0] / s, v[1] / s, v[2] / s};
    };
    const auto difference = [&frozen](std::size_t i, std::size_t j) {
        const Point a = position(frozen.state, i);
        const Point b = position(frozen.state, j);
        return Point{b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    };
    const auto inner = [](Point a, Point b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
    const Point v = difference(4, 12);
    const double r = std::sqrt(inner(v, v));
    const double x = (r - params.link_flat) / (params.link_r0 - params.link_flat);
    const double link = -params.link_nu * std::log(1.0 - x * x);
    const double well = std::exp(-(r - params.well_center) * (r - params.well_center) /
                                 (2.0 * params.well_width * params.well_width));
    const Point ta = reg(difference(2, 5));
    const Point tb = reg(difference(10, 13));
    const Point e = reg(v);
    const double anisotropy = params.a0 + (1.0 - params.a0) * std::pow(inner(ta, tb), 2) *
                                              (1.0 - std::pow(inner(ta, e), 2)) * (1.0 - std::pow(inner(tb, e), 2));

    stickers::StickerState state = stickers::make_sticker_state(2);
    state.graph.link(0, 1);
    state.z = {1, 1};
    const stickers::StickerEnergy both_o = model.energy(frozen.state, state);
    CHECK_NEAR(both_o.link, link, 1e-12 * link);
    CHECK_NEAR(both_o.well, -params.eps_oo * well * anisotropy, 1e-12);
    CHECK_NEAR(both_o.switching, 2.0 * params.dg0, 1e-14);
    CHECK(both_o.triplet == 0.0);
    test::note(std::format("r = {:.4f}, A_OO = {:.4f}", r, anisotropy));

    state.z = {1, 0};
    CHECK_NEAR(model.energy(frozen.state, state).well, -params.eps_do * well, 1e-12);
}

MNEMO_TEST(sticker_forces_match_finite_differences) {
    const Frozen frozen = ladder(4, 7);
    stickers::StickerState state = stickers::make_sticker_state(4);
    state.graph.link(0, 1);
    state.graph.link(1, 2);
    state.graph.link(2, 3);
    state.z = {1, 1, 1, 1};  // O-O edges and two O-O-O triplets
    check_sticker_finite_differences(frozen, stickers::StickerParams{}, state);
    state.z = {1, 1, 1, 0};  // one triplet, a D-O edge
    check_sticker_finite_differences(frozen, stickers::StickerParams{}, state);
    stickers::StickerParams isotropic;
    isotropic.a0 = 1.0;
    check_sticker_finite_differences(frozen, isotropic, state);
    stickers::StickerParams walled;  // every edge, about 1.05 long, on the tether's wall
    walled.link_flat = 0.6;
    check_sticker_finite_differences(frozen, walled, state);
}

MNEMO_TEST(link_tether_is_flat_then_walls_off_at_r_link) {
    // U_link = 0 up to r_f, then -nu ln(1 - x^2) with x = (r - r_f) / (R_link - r_f); a link at R_link is
    // an error. With r_f = 0 and nu = k R_link^2 / 2 it is the FENE form the layer had before.
    const Frozen frozen = ladder(2, 4);
    stickers::StickerState state = stickers::make_sticker_state(2);
    state.graph.link(0, 1);
    const Point anchor = position(frozen.state, 4);
    const auto link_energy = [&](const stickers::StickerParams& params, double r) {
        core::State moved = frozen.state;
        place(moved, 12, {anchor[0], anchor[1] + r, anchor[2]});
        const stickers::StickerModel model(frozen.topology, params, forces::BendParams{});
        return model.energy(moved, state).link;
    };
    const stickers::StickerParams params;
    CHECK(link_energy(params, 0.9) == 0.0);
    CHECK(link_energy(params, params.link_flat) == 0.0);
    for (const double r : {1.25, 1.4, 1.49}) {
        const double x = (r - params.link_flat) / (params.link_r0 - params.link_flat);
        const double expected = -params.link_nu * std::log(1.0 - x * x);
        CHECK_NEAR(link_energy(params, r), expected, 1e-12 * expected);
    }
    CHECK_THROWS(link_energy(params, params.link_r0), std::domain_error);

    stickers::StickerParams fene;
    fene.link_flat = 0.0;
    fene.link_nu = 0.5 * 2.0 * fene.link_r0 * fene.link_r0;  // link_k = 2
    for (const double r : {0.5, 1.0, 1.3}) {
        const double expected = -0.5 * 2.0 * fene.link_r0 * fene.link_r0 *
                                std::log(1.0 - r * r / (fene.link_r0 * fene.link_r0));
        CHECK_NEAR(link_energy(fene, r), expected, 1e-12 * expected);
    }
}

MNEMO_TEST(sticker_forces_carry_no_net_force_or_torque) {
    const Frozen frozen = ladder(4, 8);
    stickers::StickerState state = stickers::make_sticker_state(4);
    state.graph.link(0, 1);
    state.graph.link(1, 2);
    state.graph.link(2, 3);
    state.z = {1, 1, 1, 1};
    const stickers::StickerModel model(frozen.topology, stickers::StickerParams{}, forces::BendParams{});
    core::State forces_state = frozen.state;
    forces_state.zero_forces();
    (void)model.add_forces(forces_state, state);
    double net[3] = {0.0, 0.0, 0.0};
    double torque[3] = {0.0, 0.0, 0.0};
    double scale = 0.0;
    for (std::size_t i = 0; i < forces_state.size(); ++i) {
        const Point r = position(forces_state, i);
        const Point f{forces_state.fx[i], forces_state.fy[i], forces_state.fz[i]};
        for (int axis = 0; axis < 3; ++axis) {
            net[axis] += f[static_cast<std::size_t>(axis)];
        }
        torque[0] += r[1] * f[2] - r[2] * f[1];
        torque[1] += r[2] * f[0] - r[0] * f[2];
        torque[2] += r[0] * f[1] - r[1] * f[0];
        scale += std::sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]) * std::sqrt(f[0] * f[0] + f[1] * f[1] + f[2] * f[2]);
    }
    CHECK(scale > 0.0);
    for (int axis = 0; axis < 3; ++axis) {
        CHECK(std::abs(net[axis]) <= 1e-12 * scale);
        CHECK(std::abs(torque[axis]) <= 1e-12 * scale);
    }
}

MNEMO_TEST(local_dh_matches_global_energy_for_every_pentad_state) {
    // T2, exact part: for all 253 graphs x 32 motif states and every allowed event, the incremental dH of
    // the reaction step equals the change of the full H. With symmetric clocks and Metropolis acceptance
    // this is what detailed balance rests on.
    const Frozen frozen = pentad();
    const stickers::StickerParams params = pentad_params();
    const stickers::StickerModel model(frozen.topology, params, kPentadBend);
    const stickers::TermContext context{frozen.topology, params, frozen.state};
    const PairList list = all_pairs(5);
    double worst = 0.0;
    std::size_t checks = 0;
    for (const std::uint32_t mask : valence_two_masks(list)) {
        for (std::uint32_t bits = 0; bits < 32; ++bits) {
            stickers::StickerState state = state_from(list, mask, bits);
            const double before = reaction_hamiltonian(frozen, model, state, kPentadBend);
            for (const auto& pair : list.pairs) {
                if (!state.graph.has_edge(pair[0], pair[1]) && !state.graph.can_link(pair[0], pair[1])) {
                    continue;
                }
                const double incremental = stickers::edge_toggle_delta(context, state, pair[0], pair[1]);
                stickers::StickerState after = state;
                if (after.graph.has_edge(pair[0], pair[1])) {
                    after.graph.unlink(pair[0], pair[1]);
                } else {
                    after.graph.link(pair[0], pair[1]);
                }
                const double global = reaction_hamiltonian(frozen, model, after, kPentadBend) - before;
                worst = test::worst_of(worst, std::abs(incremental - global));
                ++checks;
            }
            for (std::uint32_t a = 0; a < 5; ++a) {
                const double incremental = stickers::switch_delta(context, state, kPentadBend, a);
                stickers::StickerState after = state;
                after.z[a] = static_cast<std::uint8_t>(after.z[a] == 0 ? 1 : 0);
                const double global = reaction_hamiltonian(frozen, model, after, kPentadBend) - before;
                worst = test::worst_of(worst, std::abs(incremental - global));
                ++checks;
            }
            // The deltas must leave the state as they found it.
            CHECK(mask_of(list, state.graph) == mask && z_bits_of(state) == bits);
        }
    }
    test::note(std::format("{} events checked, largest |dH_local - dH_global| {:.2e}", checks, worst));
    CHECK(worst < 1e-12);
}

MNEMO_TEST(reaction_step_samples_the_boltzmann_distribution) {
    // T2, sampling part: the reaction step alone, at frozen positions, against exp(-H / kT) / Z over the
    // 253 x 32 = 8096 states: edge occupancies, O probabilities and the (edges, O motifs) classes with
    // batch-mean errors, then the balance of transition counts i -> j against j -> i.
    const Frozen frozen = pentad();
    const stickers::StickerParams params = pentad_params();
    stickers::StickerModel model(frozen.topology, params, kPentadBend);
    const PairList list = all_pairs(5);
    const std::vector<std::uint32_t> masks = valence_two_masks(list);
    std::vector<int> index_of_mask(1U << list.pairs.size(), -1);
    for (std::size_t g = 0; g < masks.size(); ++g) {
        index_of_mask[masks[g]] = static_cast<int>(g);
    }
    const std::size_t states = masks.size() * 32;

    // Exact distribution.
    std::vector<double> weight(states);
    double lowest = 1e300;
    for (std::size_t g = 0; g < masks.size(); ++g) {
        for (std::uint32_t bits = 0; bits < 32; ++bits) {
            weight[g * 32 + bits] = reaction_hamiltonian(frozen, model, state_from(list, masks[g], bits), kPentadBend);
            lowest = std::min(lowest, weight[g * 32 + bits]);
        }
    }
    double partition = 0.0;
    for (double& w : weight) {
        w = std::exp(-(w - lowest));
        partition += w;
    }
    for (double& w : weight) {
        w /= partition;
    }

    // Observables: 10 edge occupancies, 5 O probabilities, 36 (edges, O) classes.
    constexpr std::size_t kObservables = 10 + 5 + 36;
    const auto observe = [&](std::size_t index, std::array<double, kObservables>& sink, double amount) {
        const std::uint32_t mask = masks[index / 32];
        const auto bits = static_cast<std::uint32_t>(index % 32);
        for (std::size_t k = 0; k < 10; ++k) {
            sink[k] += ((mask >> k) & 1U) * amount;
        }
        for (std::size_t a = 0; a < 5; ++a) {
            sink[10 + a] += ((bits >> a) & 1U) * amount;
        }
        const auto edges = static_cast<std::size_t>(std::popcount(mask));
        const auto ordered = static_cast<std::size_t>(std::popcount(bits));
        sink[15 + 6 * edges + ordered] += amount;
    };
    std::array<double, kObservables> exact{};
    for (std::size_t s = 0; s < states; ++s) {
        observe(s, exact, weight[s]);
    }

    constexpr std::uint64_t kBurnIn = 2000;
    constexpr std::size_t kBatches = 50;
    constexpr std::uint64_t kBatchSteps = 6000;
    stickers::StickerState state = stickers::make_sticker_state(5);
    stickers::ReactionCounts counts;
    std::uint64_t step = 0;
    for (; step < kBurnIn; ++step) {
        (void)model.react(frozen.state, state, 1.0, 1.0, 11, step, counts);
    }
    std::vector<std::array<double, kObservables>> batch(kBatches);
    std::unordered_map<std::uint64_t, std::uint64_t> transitions;
    std::size_t previous = static_cast<std::size_t>(index_of_mask[mask_of(list, state.graph)]) * 32 + z_bits_of(state);
    for (std::size_t b = 0; b < kBatches; ++b) {
        batch[b].fill(0.0);
        for (std::uint64_t k = 0; k < kBatchSteps; ++k, ++step) {
            (void)model.react(frozen.state, state, 1.0, 1.0, 11, step, counts);
            const std::size_t now =
                static_cast<std::size_t>(index_of_mask[mask_of(list, state.graph)]) * 32 + z_bits_of(state);
            observe(now, batch[b], 1.0 / static_cast<double>(kBatchSteps));
            if (now != previous) {
                ++transitions[static_cast<std::uint64_t>(previous) * states + now];
            }
            previous = now;
        }
    }

    double worst_z = 0.0;
    double worst_gap = 0.0;
    for (std::size_t o = 0; o < kObservables; ++o) {
        double mean = 0.0;
        for (const auto& values : batch) {
            mean += values[o] / static_cast<double>(kBatches);
        }
        double variance = 0.0;
        for (const auto& values : batch) {
            variance += (values[o] - mean) * (values[o] - mean) / static_cast<double>(kBatches - 1);
        }
        const double error = std::sqrt(variance / static_cast<double>(kBatches));
        const double gap = std::abs(mean - exact[o]);
        worst_gap = test::worst_of(worst_gap, gap);
        worst_z = test::worst_of(worst_z, gap / std::max(error, 1e-12));
        CHECK(gap <= 5.0 * error + 2e-3);
    }

    double chi2 = 0.0;
    std::size_t pairs = 0;
    for (const auto& [key, forward] : transitions) {
        const std::uint64_t from = key / states;
        const std::uint64_t to = key % states;
        if (from > to) {
            continue;
        }
        const auto found = transitions.find(to * states + from);
        const std::uint64_t backward = found == transitions.end() ? 0 : found->second;
        const double total = static_cast<double>(forward + backward);
        if (total < 30.0) {
            continue;
        }
        const double gap = static_cast<double>(forward) - static_cast<double>(backward);
        chi2 += gap * gap / total;
        ++pairs;
    }
    test::note(std::format("{} observables: largest |gap| {:.4f}, largest gap / error {:.2f}", kObservables,
                           worst_gap, worst_z));
    test::note(std::format("flux balance over {} state pairs: chi2 {:.1f} (expected about {})", pairs, chi2, pairs));
    test::note(std::format("events: {} links, {} unlinks, {} D->O, {} O->D, {} refused", counts.links,
                           counts.unlinks, counts.to_o, counts.to_d, counts.refused));
    CHECK(pairs > 100);
    CHECK(chi2 < static_cast<double>(pairs) + 6.0 * std::sqrt(2.0 * static_cast<double>(pairs)));
}

MNEMO_TEST(without_new_links_edges_only_break_and_at_the_same_rate) {
    // One edge at frozen positions, 4000 independent streams: with -new-links off nothing links, a broken edge stays
    // broken, and the first break of every stream falls on the very step of the run that may link again.
    const Frozen frozen = pentad();
    stickers::StickerParams params = pentad_params();
    params.switch_rate = 0.0;
    stickers::StickerParams closed = params;
    closed.new_links = false;
    stickers::StickerModel open_model(frozen.topology, params, kPentadBend);
    stickers::StickerModel closed_model(frozen.topology, closed, kPentadBend);
    std::size_t broken = 0;
    std::uint64_t relinks = 0;
    for (std::uint64_t seed = 1; seed <= 4000; ++seed) {
        stickers::StickerState a = stickers::make_sticker_state(5);
        stickers::StickerState b = stickers::make_sticker_state(5);
        a.graph.link(0, 1);
        b.graph.link(0, 1);
        stickers::ReactionCounts ca;
        stickers::ReactionCounts cb;
        std::vector<stickers::ReactionEvent> la;
        std::vector<stickers::ReactionEvent> lb;
        for (std::uint64_t step = 0; step < 20; ++step) {
            (void)closed_model.react(frozen.state, b, 1.0, 1.0, seed, step, cb, &lb);
            if (la.empty()) {
                (void)open_model.react(frozen.state, a, 1.0, 1.0, seed, step, ca, &la);
            }
        }
        CHECK(cb.links == 0 && cb.unlinks <= 1);
        CHECK(b.graph.has_edge(0, 1) == (cb.unlinks == 0));
        relinks += ca.links;
        broken += cb.unlinks;
        // While no other edge has formed the two runs are the same run.
        if (!la.empty() && la.front().kind == stickers::ReactionKind::kUnlink) {
            CHECK(!lb.empty() && lb.front() == la.front());
        }
    }
    test::note(std::format("4000 streams of 20 steps: {} broke; the open runs made {} links first", broken, relinks));
    CHECK(broken > 0 && relinks > 0);
}

MNEMO_TEST(forbidden_links_do_not_return_and_every_other_pair_still_links) {
    // Edges 0-1 and 2-3 at the start of 2000 independent streams, both forbidden to link again. They break and never
    // return, while other pairs link; until the first refused return the stream is that of the run without the ban.
    const Frozen frozen = pentad();
    stickers::StickerParams params = pentad_params();
    params.switch_rate = 0.0;
    stickers::StickerModel open_model(frozen.topology, params, kPentadBend);
    stickers::StickerModel barred_model(frozen.topology, params, kPentadBend);
    stickers::StickerState start = stickers::make_sticker_state(5);
    start.graph.link(0, 1);
    start.graph.link(2, 3);
    barred_model.forbid_links(start.graph);
    const auto old_pair = [](const stickers::ReactionEvent& e) { return (e.a == 0 && e.b == 1) || (e.a == 2 && e.b == 3); };
    std::uint64_t broken = 0;
    std::uint64_t returned = 0;
    std::uint64_t others = 0;
    std::uint64_t split = 0;
    for (std::uint64_t seed = 1; seed <= 2000; ++seed) {
        stickers::StickerState a = start;
        stickers::StickerState b = start;
        stickers::ReactionCounts ca;
        stickers::ReactionCounts cb;
        std::vector<stickers::ReactionEvent> la;
        std::vector<stickers::ReactionEvent> lb;
        for (std::uint64_t step = 0; step < 40; ++step) {
            (void)open_model.react(frozen.state, a, 1.0, 1.0, seed, step, ca, &la);
            (void)barred_model.react(frozen.state, b, 1.0, 1.0, seed, step, cb, &lb);
        }
        for (const stickers::ReactionEvent& e : lb) {
            const bool link = e.kind == stickers::ReactionKind::kLink;
            CHECK(!(link && old_pair(e)));
            others += link ? 1 : 0;
            broken += (!link && old_pair(e)) ? 1 : 0;
        }
        std::size_t i = 0;
        while (i < la.size() && !(la[i].kind == stickers::ReactionKind::kLink && old_pair(la[i]))) {
            CHECK(i < lb.size() && la[i] == lb[i]);
            ++i;
        }
        split += i < la.size() ? 1 : 0;
        for (const stickers::ReactionEvent& e : la) {
            returned += (e.kind == stickers::ReactionKind::kLink && old_pair(e)) ? 1 : 0;
        }
        CHECK(b.graph.check().empty());
    }
    test::note(std::format("2000 streams of 40 steps: {} old edges broke, {} others formed; without the ban {} old "
                           "edges came back, in {} streams",
                           broken, others, returned, split));
    CHECK(broken > 2000 && others > 2000 && returned > 2000);
    CHECK_THROWS(barred_model.forbid_links(stickers::StickerGraph(4)), std::invalid_argument);
}

MNEMO_TEST(only_links_keeps_motifs_to_their_given_partners_and_leaves_the_rest_free) {
    // Pairs 0-1 and 1-2 are given, 3 and 4 have no partner there: 0-1, 1-2 and 3-4 may link, the seven other pairs may
    // not. An edge 2-3 of the start breaks and does not return. A graph where every motif is free changes nothing.
    const Frozen frozen = pentad();
    stickers::StickerParams params = pentad_params();
    params.switch_rate = 0.0;
    stickers::StickerModel open_model(frozen.topology, params, kPentadBend);
    stickers::StickerModel free_model(frozen.topology, params, kPentadBend);
    stickers::StickerModel only_model(frozen.topology, params, kPentadBend);
    stickers::StickerGraph given(5);
    given.link(0, 1);
    given.link(1, 2);
    only_model.only_links(given);
    free_model.only_links(stickers::StickerGraph(5));
    stickers::StickerState start = stickers::make_sticker_state(5);
    start.graph.link(2, 3);
    std::array<std::uint64_t, 3> formed{};
    std::uint64_t broken = 0;
    std::uint64_t elsewhere = 0;
    for (std::uint64_t seed = 1; seed <= 2000; ++seed) {
        stickers::StickerState a = start;
        stickers::StickerState b = start;
        stickers::StickerState c = start;
        stickers::ReactionCounts ca;
        stickers::ReactionCounts cb;
        stickers::ReactionCounts cc;
        std::vector<stickers::ReactionEvent> la;
        std::vector<stickers::ReactionEvent> lb;
        std::vector<stickers::ReactionEvent> lc;
        for (std::uint64_t step = 0; step < 40; ++step) {
            (void)open_model.react(frozen.state, a, 1.0, 1.0, seed, step, ca, &la);
            (void)free_model.react(frozen.state, b, 1.0, 1.0, seed, step, cb, &lb);
            (void)only_model.react(frozen.state, c, 1.0, 1.0, seed, step, cc, &lc);
        }
        CHECK(la == lb);
        for (const stickers::ReactionEvent& e : la) {
            elsewhere += (e.kind == stickers::ReactionKind::kLink && !(e.a == 0 && e.b == 1) && !(e.a == 1 && e.b == 2) &&
                          !(e.a == 3 && e.b == 4)) ? 1 : 0;
        }
        for (const stickers::ReactionEvent& e : lc) {
            const int k = e.a == 0 && e.b == 1 ? 0 : e.a == 1 && e.b == 2 ? 1 : e.a == 3 && e.b == 4 ? 2 : -1;
            if (e.kind == stickers::ReactionKind::kLink) {
                CHECK(k >= 0);
                ++formed[static_cast<std::size_t>(k)];
            } else if (e.a == 2 && e.b == 3) {
                ++broken;
            }
        }
        CHECK(c.graph.check().empty());
    }
    test::note(std::format("2000 streams of 40 steps: links 0-1 {}, 1-2 {}, 3-4 {}; the edge 2-3 broke {} times; without "
                           "the rule {} links of other pairs",
                           formed[0], formed[1], formed[2], broken, elsewhere));
    CHECK(formed[0] > 2000 && formed[1] > 2000 && formed[2] > 2000 && broken > 1000 && broken <= 2000 && elsewhere > 2000);
    CHECK_THROWS(only_model.only_links(stickers::StickerGraph(4)), std::invalid_argument);
}

MNEMO_TEST(md_with_stickers_keeps_the_graph_valid_and_the_energy_book) {
    // T1: after every step the graph is valid (valence <= 2, mutual sorted slots, no self links) and every
    // edge is shorter than R_link; momentum stays at zero, and kinetic + potential + bath stays constant
    // although reactions keep changing H.
    const model::Topology topology = model::make_uniform_topology(16, {32, 4, 4});
    core::State state = model::make_lattice_state(topology, 0.85, 0.05, 31);
    md::assign_maxwell_boltzmann(state, 1.0, 1.0, 31);
    forces::ForceFieldParams field_params;
    field_params.bend = {.kappa_spacer = 0.5, .kappa_d = 1.0, .kappa_o = 3.0, .delta = 0.1};
    stickers::StickerParams sticker_params;
    sticker_params.bond_rate = 20.0;
    sticker_params.switch_rate = 2.0;
    md::IntegratorParams params;
    params.dt = 0.002;
    exec::Executor executor(1);
    forces::ForceField field(topology, field_params, simd::best_isa(simd::detect_cpu_features()), params.dpd_cutoff);
    stickers::StickerModel model(topology, sticker_params, field_params.bend);
    md::Integrator integrator(field, params, 5, &model);
    stickers::StickerState sticker_state = stickers::make_sticker_state(topology.motif_count());

    const forces::EnergyTerms first_energy = integrator.prime(state, sticker_state, executor);
    const double first = md::kinetic_energy(state, 1.0) + first_energy.total();
    double worst_drift = 0.0;
    double worst_momentum = 0.0;
    double longest_edge = 0.0;
    std::string problem;
    for (int step = 0; step < 1000 && problem.empty(); ++step) {
        const forces::EnergyTerms energy = integrator.step(state, sticker_state, executor);
        problem = sticker_state.graph.check();
        for (std::uint32_t a = 0; a < sticker_state.z.size(); ++a) {
            if (sticker_state.z[a] > 1) {
                problem = std::format("motif {} has state {}", a, sticker_state.z[a]);
            }
            for (const std::uint32_t b : sticker_state.graph.partners(a)) {
                if (b == stickers::kNoMotif) {
                    continue;
                }
                const std::size_t i = topology.motif_sticker[a];
                const std::size_t j = topology.motif_sticker[b];
                const double dx = core::minimum_image(state.x[i] - state.x[j], state.box.lx, state.box.inv_lx);
                const double dy = core::minimum_image(state.y[i] - state.y[j], state.box.ly, state.box.inv_ly);
                const double dz = core::minimum_image(state.z[i] - state.z[j], state.box.lz, state.box.inv_lz);
                longest_edge = test::worst_of(longest_edge, std::sqrt(dx * dx + dy * dy + dz * dz));
            }
        }
        const double conserved = md::kinetic_energy(state, 1.0) + energy.total() + integrator.bath_energy();
        worst_drift = test::worst_of(worst_drift, std::abs(conserved - first));
        for (const double p : md::total_momentum(state, 1.0)) {
            worst_momentum = test::worst_of(worst_momentum, std::abs(p));
        }
    }
    const stickers::ReactionCounts& counts = integrator.reaction_counts();
    test::note(std::format("{} links, {} unlinks, {} D->O, {} O->D; {} edges and longest {:.3f} at the end", counts.links,
                           counts.unlinks, counts.to_o, counts.to_d, sticker_state.graph.edge_count(), longest_edge));
    test::note(std::format("conserved energy moved at most {:.3e} per bead; |P| at most {:.2e}",
                           worst_drift / static_cast<double>(state.size()), worst_momentum));
    CHECK(problem.empty());
    CHECK(longest_edge < sticker_params.link_r0);
    CHECK(counts.links > 100 && counts.unlinks > 10 && counts.to_o > 0 && counts.to_d > 0);
    CHECK(worst_drift / static_cast<double>(state.size()) < 5e-3);
    CHECK(worst_momentum < 1e-10);
}

MNEMO_TEST(forces_after_reactions_equal_a_fresh_evaluation) {
    // J runs after the second half kick. When it changes the graph or motif states, the integrator puts
    // back the backbone forces of that step's evaluation (with bending recomputed if a motif switched) and
    // adds the sticker forces of the new graph; the next step's first half kick must see exactly the
    // forces and energies that a full evaluation at the new graph and motif states gives.
    const model::Topology topology = model::make_uniform_topology(16, {32, 4, 4});
    core::State state = model::make_lattice_state(topology, 0.85, 0.05, 51);
    md::assign_maxwell_boltzmann(state, 1.0, 1.0, 51);
    forces::ForceFieldParams field_params;
    field_params.bend = {.kappa_spacer = 0.5, .kappa_d = 1.0, .kappa_o = 3.0, .delta = 0.1};
    stickers::StickerParams sticker_params;
    sticker_params.bond_rate = 20.0;
    sticker_params.switch_rate = 5.0;
    sticker_params.dg0 = 0.5;
    md::IntegratorParams params;
    exec::Executor executor(3);
    forces::ForceField field(topology, field_params, simd::best_isa(simd::detect_cpu_features()), params.dpd_cutoff);
    stickers::StickerModel model(topology, sticker_params, field_params.bend);
    md::Integrator integrator(field, params, 7, &model);
    stickers::StickerState sticker_state = stickers::make_sticker_state(topology.motif_count());
    (void)integrator.prime(state, sticker_state, executor);
    int switch_steps = 0;
    int link_only_steps = 0;
    int mismatches = 0;
    for (int step = 0; step < 300; ++step) {
        const stickers::ReactionCounts before = integrator.reaction_counts();
        const forces::EnergyTerms energy = integrator.step(state, sticker_state, executor);
        const stickers::ReactionCounts& after = integrator.reaction_counts();
        const bool switched = after.to_o != before.to_o || after.to_d != before.to_d;
        const bool relinked = after.links != before.links || after.unlinks != before.unlinks;
        switch_steps += switched ? 1 : 0;
        link_only_steps += (relinked && !switched) ? 1 : 0;
        // The same field: positions have not moved since its last evaluation, so the list is the same.
        core::State fresh = state;
        forces::EnergyTerms expected = field.compute(fresh, sticker_state.z, executor);
        expected.sticker = model.add_forces(fresh, sticker_state).total();
        const bool same = fresh.fx == state.fx && fresh.fy == state.fy && fresh.fz == state.fz &&
                          expected.wca == energy.wca && expected.fene == energy.fene &&
                          expected.bend == energy.bend && expected.sticker == energy.sticker;
        mismatches += same ? 0 : 1;
    }
    test::note(std::format("{} steps with a motif switch, {} with only edge events; {} mismatches", switch_steps,
                           link_only_steps, mismatches));
    CHECK(switch_steps > 5);
    CHECK(link_only_steps > 5);
    CHECK(mismatches == 0);
}

MNEMO_TEST(sticker_trajectory_does_not_depend_on_thread_count) {
    const model::Topology topology = model::make_uniform_topology(16, {32, 4, 4});
    stickers::StickerParams sticker_params;
    sticker_params.bond_rate = 20.0;
    sticker_params.switch_rate = 2.0;
    const auto run = [&](std::size_t threads) {
        core::State state = model::make_lattice_state(topology, 0.85, 0.05, 41);
        md::assign_maxwell_boltzmann(state, 1.0, 1.0, 41);
        md::IntegratorParams params;
        exec::Executor executor(threads);
        forces::ForceField field(topology, forces::ForceFieldParams{}, simd::best_isa(simd::detect_cpu_features()),
                                 params.dpd_cutoff);
        stickers::StickerModel model(topology, sticker_params, forces::BendParams{});
        md::Integrator integrator(field, params, 6, &model);
        stickers::StickerState sticker_state = stickers::make_sticker_state(topology.motif_count());
        (void)integrator.prime(state, sticker_state, executor);
        for (int step = 0; step < 300; ++step) {
            (void)integrator.step(state, sticker_state, executor);
        }
        return std::pair{std::move(state), std::move(sticker_state)};
    };
    const auto [one, one_stickers] = run(1);
    const auto [four, four_stickers] = run(4);
    CHECK(one.x == four.x);
    CHECK(one.vz == four.vz);
    CHECK(one_stickers.z == four_stickers.z);
    CHECK(one_stickers.graph.edge_count() == four_stickers.graph.edge_count());
    CHECK(one_stickers.graph.edge_count() > 0);
    for (std::uint32_t a = 0; a < one_stickers.z.size(); ++a) {
        CHECK((one_stickers.graph.partners(a) == four_stickers.graph.partners(a)));
    }
}

MNEMO_TEST(a_link_beyond_r_link_is_an_error) {
    Frozen frozen = ladder(2, 9);
    for (std::size_t bead = 8; bead < 16; ++bead) {
        frozen.state.y[bead] += 0.6;  // the stickers end up about 1.65 apart, beyond R_link = 1.5
    }
    stickers::StickerState state = stickers::make_sticker_state(2);
    state.graph.link(0, 1);
    const stickers::StickerModel model(frozen.topology, stickers::StickerParams{}, forces::BendParams{});
    std::string message;
    try {
        (void)model.add_forces(frozen.state, state);
    } catch (const std::domain_error& error) {
        message = error.what();
    }
    CHECK(message.starts_with("sticker link 0-1 (beads 4-12)"));
}

}  // namespace mnemo

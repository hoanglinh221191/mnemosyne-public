#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "analysis/stress_acf.hpp"
#include "app/commands.hpp"
#include "cli/options.hpp"
#include "core/state.hpp"
#include "exec/executor.hpp"
#include "forces/force_field.hpp"
#include "io/bytes.hpp"
#include "io/record.hpp"
#include "md/integrator.hpp"
#include "md/thermostat.hpp"
#include "md/velocities.hpp"
#include "model/lattice_init.hpp"
#include "model/topology.hpp"
#include "rng/pcg32.hpp"
#include "simd/isa.hpp"
#include "stickers/graph.hpp"
#include "stickers/model.hpp"
#include "stress/backbone.hpp"
#include "stress/pressure.hpp"
#include "stress/tensor.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"

namespace mnemo {
namespace {

using Point = std::array<double, 3>;

struct Linked {
    model::Topology topology;
    core::State state;
    stickers::StickerState stickers;
};

// Every backbone and sticker term on: bending at spacer, D and O beads, and a tether flat only up to 0.8 so that
// links about 1.05 long sit on its wall.
forces::ForceFieldParams backbone_params() {
    forces::ForceFieldParams params;
    params.bend = {.kappa_spacer = 0.7, .kappa_d = 1.9, .kappa_o = 5.3, .delta = 0.1};
    return params;
}

// backbone_params() with the attraction on: lambda 0.6 out to `cutoff`.
forces::ForceFieldParams attractive(double cutoff) {
    forces::ForceFieldParams params = backbone_params();
    params.attraction = {.lambda = 0.6, .cutoff = cutoff};
    return params;
}

stickers::StickerParams sticker_params() {
    stickers::StickerParams params;
    params.link_flat = 0.8;
    params.g_bind = 0.3;
    return params;
}

// Five zigzag chains of 8 beads side by side, 1.05 apart, each with one 4-bead motif (beads 2-5, sticker at
// bead 4). Chain c is tilted by 0.3 (c - 2) about the axis that joins them, so that neighbouring motifs are
// not parallel and A_OO has a gradient, and shifted along itself by 0.2 (c - 2)^2, so that the stickers lie
// on an arc and U_3 has one too; the whole is jittered and turned about its centre, in a box of 30 so that no
// periodic image is in reach. Edges 0-1 and 1-2 are O-O, so motif 1 carries a U_3 triplet; 2-3 is a D-O edge
// and 3-4 a D-D edge.
Linked every_term_cluster(std::uint64_t seed) {
    Linked linked{model::make_uniform_topology(5, {8, 1, 4}), {}, stickers::make_sticker_state(5)};
    core::State& state = linked.state;
    state.box = core::Box::cubic(30.0);
    state.resize(40);
    rng::Pcg32 random(seed, 5);
    const auto jitter = [&random] { return 0.08 * (2.0 * random.next_unit() - 1.0); };
    const double c1 = std::cos(0.9);
    const double s1 = std::sin(0.9);
    const double c2 = std::cos(-0.6);
    const double s2 = std::sin(-0.6);
    const double c3 = std::cos(0.35);
    const double s3 = std::sin(0.35);
    // R = Rz(0.9) Rx(-0.6) Rz(0.35).
    const std::array<Point, 3> r{{{c1 * c3 - s1 * c2 * s3, -c1 * s3 - s1 * c2 * c3, s1 * s2},
                                  {s1 * c3 + c1 * c2 * s3, -s1 * s3 + c1 * c2 * c3, -c1 * s2},
                                  {s2 * s3, s2 * c3, c2}}};
    for (std::size_t c = 0; c < 5; ++c) {
        const double tilt = 0.3 * (static_cast<double>(c) - 2.0);
        const double shift = 0.2 * (static_cast<double>(c) - 2.0) * (static_cast<double>(c) - 2.0);
        for (std::size_t i = 0; i < 8; ++i) {
            const double along = 0.97 * (static_cast<double>(i) - 3.5) + shift;
            const double across = i % 2 == 0 ? 0.15 : -0.15;
            const Point local{along * std::cos(tilt) - across * std::sin(tilt) + jitter(),
                              1.05 * (static_cast<double>(c) - 2.0) + jitter(),
                              along * std::sin(tilt) + across * std::cos(tilt) + jitter()};
            const std::size_t bead = 8 * c + i;
            state.x[bead] = 15.0 + r[0][0] * local[0] + r[0][1] * local[1] + r[0][2] * local[2];
            state.y[bead] = 15.0 + r[1][0] * local[0] + r[1][1] * local[1] + r[1][2] * local[2];
            state.z[bead] = 15.0 + r[2][0] * local[0] + r[2][1] * local[1] + r[2][2] * local[2];
        }
    }
    linked.stickers.graph.link(0, 1);
    linked.stickers.graph.link(1, 2);
    linked.stickers.graph.link(2, 3);
    linked.stickers.graph.link(3, 4);
    linked.stickers.z = {1, 1, 1, 0, 0};
    return linked;
}

// 16 chains of 32 beads (4 motifs each) on a jittered lattice at density 0.85, with every pair of stickers
// closer than 1.25 linked while both have a free slot, and motif states D, O, O, D, O, O, ...
Linked linked_melt() {
    Linked linked{model::make_uniform_topology(16, {32, 4, 4}), {}, stickers::make_sticker_state(64)};
    linked.state = model::make_lattice_state(linked.topology, 0.85, 0.1, 17);
    const core::State& state = linked.state;
    const core::Box& box = state.box;
    for (std::uint32_t a = 0; a < 64; ++a) {
        linked.stickers.z[a] = a % 3 == 0 ? 0 : 1;
        for (std::uint32_t b = a + 1; b < 64; ++b) {
            const std::size_t i = linked.topology.motif_sticker[a];
            const std::size_t j = linked.topology.motif_sticker[b];
            const double dx = core::minimum_image(state.x[i] - state.x[j], box.lx, box.inv_lx);
            const double dy = core::minimum_image(state.y[i] - state.y[j], box.ly, box.inv_ly);
            const double dz = core::minimum_image(state.z[i] - state.z[j], box.lz, box.inv_lz);
            if (dx * dx + dy * dy + dz * dz < 1.25 * 1.25 && linked.stickers.graph.can_link(a, b)) {
                linked.stickers.graph.link(a, b);
            }
        }
    }
    return linked;
}

// Energy of each kind of term, in the order of the virial parts.
struct TermValues {
    std::array<double, 4> values{};  // wca, fene, bend, sticker

    [[nodiscard]] double total() const noexcept { return values[0] + values[1] + values[2] + values[3]; }
};

constexpr std::array<const char*, 4> kTermNames{"WCA", "FENE", "bend", "sticker"};

TermValues energies(const Linked& linked, forces::ForceField& field, const stickers::StickerModel& model,
                    core::State probe, exec::Executor& executor) {
    const forces::EnergyTerms backbone = field.compute(probe, linked.stickers.z, executor);
    return {{backbone.wca, backbone.fene, backbone.bend, model.energy(probe, linked.stickers).total()}};
}

std::array<stress::Tensor, 4> virials(const Linked& linked, forces::ForceField& field,
                                      const stickers::StickerModel& model, exec::Executor& executor) {
    core::State evaluated = linked.state;
    (void)field.compute(evaluated, linked.stickers.z, executor);
    const stress::BackboneVirial backbone = stress::backbone_virial(
        linked.topology, field.params(), field.neighbor_list(), evaluated, linked.stickers.z, executor);
    return {backbone.wca, backbone.fene, backbone.bend, model.virial(evaluated, linked.stickers)};
}

double largest_component(const stress::Tensor& w) {
    double largest = 0.0;
    for (const double value : w.value) {
        largest = test::worst_of(largest, std::abs(value));
    }
    return largest;
}

// Mean and standard error of a series from `blocks` consecutive blocks.
struct MeanError {
    double mean = 0.0;
    double error = 0.0;
};

MeanError block_mean(const std::vector<double>& series, std::size_t blocks) {
    const std::size_t per = series.size() / blocks;
    std::vector<double> means(blocks, 0.0);
    for (std::size_t b = 0; b < blocks; ++b) {
        for (std::size_t k = 0; k < per; ++k) {
            means[b] += series[b * per + k] / static_cast<double>(per);
        }
    }
    MeanError result;
    for (const double m : means) {
        result.mean += m / static_cast<double>(blocks);
    }
    double variance = 0.0;
    for (const double m : means) {
        variance += (m - result.mean) * (m - result.mean) / static_cast<double>(blocks - 1);
    }
    result.error = std::sqrt(variance / static_cast<double>(blocks));
    return result;
}

double third_of_trace(const stress::Tensor& t) { return (t(0, 0) + t(1, 1) + t(2, 2)) / 3.0; }

// Pressure parts every `every` steps of an MD run, after `burn_in` steps.
struct PressureSeries {
    std::vector<stress::PressureParts> rows;
    double volume = 0.0;
    double temperature = 0.0;  // mean kinetic temperature over the rows
};

PressureSeries pressure_run(const model::Topology& topology, core::State state,
                            const forces::ForceFieldParams& field_params, const md::IntegratorParams& params,
                            std::size_t burn_in, std::size_t steps, std::size_t every, std::size_t threads) {
    exec::Executor executor(threads);
    const double list_cutoff = params.thermostat == md::Thermostat::kDpd ? params.dpd_cutoff : 0.0;
    forces::ForceField field(topology, field_params, simd::best_isa(simd::detect_cpu_features()), list_cutoff);
    md::Integrator integrator(field, params, 23);
    stickers::StickerState sticker_state = stickers::make_sticker_state(topology.motif_count());
    (void)integrator.prime(state, sticker_state.z, executor);
    for (std::size_t step = 0; step < burn_in; ++step) {
        (void)integrator.step(state, sticker_state.z, executor);
    }
    stress::ImpulseSum impulses;
    integrator.set_impulse_sum(&impulses);
    PressureSeries series;
    series.volume = state.box.volume();
    const std::size_t dof = params.thermostat == md::Thermostat::kLangevin ? 3 * state.size() : 3 * state.size() - 3;
    for (std::size_t step = 1; step <= steps; ++step) {
        (void)integrator.step(state, sticker_state.z, executor);
        if (step % every == 0) {
            series.rows.push_back(stress::measure_pressure(topology, field, nullptr, state, sticker_state, params.mass,
                                                           params.dt, impulses, executor));
            impulses = {};
            series.temperature += md::kinetic_temperature(md::kinetic_energy(state, params.mass), dof);
        }
    }
    series.temperature /= static_cast<double>(series.rows.size());
    return series;
}

// d/dh by the five-point stencil (error O(h^4)).
template <class Function>
TermValues derivative(Function&& energy_at, double h) {
    const TermValues up = energy_at(h);
    const TermValues down = energy_at(-h);
    const TermValues up2 = energy_at(2.0 * h);
    const TermValues down2 = energy_at(-2.0 * h);
    TermValues slope;
    for (std::size_t k = 0; k < 4; ++k) {
        slope.values[k] =
            (8.0 * (up.values[k] - down.values[k]) - (up2.values[k] - down2.values[k])) / (12.0 * h);
    }
    return slope;
}

}  // namespace

MNEMO_TEST(affine_work_equals_the_virial_of_every_term) {
    // r -> c + (I + eps)(r - c) for each of the nine components of eps, on a cluster far from any boundary:
    // -dU/d(eps_ab) from the engine's own energies (ForceField::compute and StickerModel::energy) by central
    // differences must equal W_ba, W = sum_i r_i (x) F_i, for every term and for their sum. The sticker layer is
    // also checked one part at a time, so that a small part cannot hide under a large one. The backbone runs once
    // more with the attraction, whose force jumps at r_c: r_c goes where no pair comes within 1e-3 of it, about
    // twice as far as the largest strain below (2e-4) moves a pair near r_c.
    const Linked linked = every_term_cluster(3);
    exec::Executor executor(1);
    const Point centre{15.0, 15.0, 15.0};
    const test::ClearCutoff clear = test::cutoff_clear_of_pairs(linked.state, 2.3, 2.7);
    CHECK(clear.gap > 1e-3);

    stickers::StickerParams tether = sticker_params();  // the link's wall alone
    tether.eps_dd = tether.eps_do = tether.eps_oo = 0.0;
    tether.kappa_s = 0.0;
    stickers::StickerParams well = sticker_params();  // the well with a strongly anisotropic A_OO, no wall
    well.link_flat = 1.45;
    well.a0 = 0.0;
    well.kappa_s = 0.0;
    stickers::StickerParams triplet = tether;  // U_3 alone
    triplet.link_flat = 1.45;
    triplet.kappa_s = 3.0;
    const std::array<std::pair<const char*, stickers::StickerParams>, 4> variants{
        {{"all terms", sticker_params()}, {"tether only", tether}, {"well and A_OO only", well}, {"U_3 only", triplet}}};

    for (const forces::ForceFieldParams& field_params : {backbone_params(), attractive(clear.cutoff)}) {
        forces::ForceField field(linked.topology, field_params, simd::Isa::kScalar);
        const char* pair = forces::has_attraction(field_params) ? ", attraction" : "";
        for (const auto& [label, params] : variants) {
            const stickers::StickerModel model(linked.topology, params, backbone_params().bend);
            const std::array<stress::Tensor, 4> w = virials(linked, field, model, executor);
            stress::Tensor total;
            for (const stress::Tensor& part : w) {
                total += part;
            }
            std::array<double, 5> worst{};  // per term, then the total, relative to the largest component
            for (std::size_t a = 0; a < 3; ++a) {
                for (std::size_t b = 0; b < 3; ++b) {
                    const auto energy_at = [&](double h) {
                        core::State probe = linked.state;
                        for (std::size_t i = 0; i < probe.size(); ++i) {
                            const Point d{probe.x[i] - centre[0], probe.y[i] - centre[1], probe.z[i] - centre[2]};
                            test::coordinate(probe, i, static_cast<int>(a)) += h * d[b];
                        }
                        return energies(linked, field, model, probe, executor);
                    };
                    const TermValues slope = derivative(energy_at, 1e-4);
                    for (std::size_t k = 0; k < 4; ++k) {
                        worst[k] = test::worst_of(worst[k],
                                                  std::abs(-slope.values[k] - w[k](b, a)) / largest_component(w[k]));
                    }
                    worst[4] =
                        test::worst_of(worst[4], std::abs(-slope.total() - total(b, a)) / largest_component(total));
                }
            }
            std::string text = std::format("{}{}:", label, pair);
            for (std::size_t k = 0; k < 4; ++k) {
                text += std::format(" {} {:.1e} (max |W| {:.3g});", kTermNames[k], worst[k], largest_component(w[k]));
                CHECK(largest_component(w[k]) > 0.1);
            }
            test::note(text + std::format(" sum {:.1e}", worst[4]));
            for (const double value : worst) {
                CHECK(value < 1e-7);
            }
        }
    }
    test::note(std::format("r_c {:.6f}, {:.1e} from the nearest pair", clear.cutoff, clear.gap));
}

MNEMO_TEST(affine_work_equals_the_virial_in_a_periodic_box) {
    // A linked melt: the box and the positions stretched together along x, y or z, the only deformations an
    // orthorhombic box allows. Pairs, bonds, angles and links across the boundary go through the minimum image.
    // The backbone runs once more with the attraction, its r_c where no pair comes within 1e-4 of it, about
    // twice as far as the largest stretch below (2e-5) moves a pair near r_c.
    const Linked linked = linked_melt();
    exec::Executor executor(2);
    const test::ClearCutoff clear = test::cutoff_clear_of_pairs(linked.state, 2.3, 2.7);
    CHECK(clear.gap > 1e-4);
    const stickers::StickerModel model(linked.topology, sticker_params(), backbone_params().bend);
    std::array<double, 5> worst{};  // WCA, FENE, bend, sticker, and WCA with the attraction
    for (const forces::ForceFieldParams& field_params : {backbone_params(), attractive(clear.cutoff)}) {
        forces::ForceField field(linked.topology, field_params, simd::Isa::kScalar);
        const std::array<stress::Tensor, 4> w = virials(linked, field, model, executor);
        const bool attraction = forces::has_attraction(field_params);
        for (std::size_t a = 0; a < 3; ++a) {
            const auto energy_at = [&](double h) {
                core::State probe = linked.state;
                const double stretch = 1.0 + h;
                const core::Box box = probe.box;
                probe.box = core::Box::orthorhombic(a == 0 ? stretch * box.lx : box.lx,
                                                    a == 1 ? stretch * box.ly : box.ly,
                                                    a == 2 ? stretch * box.lz : box.lz);
                for (std::size_t i = 0; i < probe.size(); ++i) {
                    test::coordinate(probe, i, static_cast<int>(a)) *= stretch;
                }
                return energies(linked, field, model, probe, executor);
            };
            const TermValues slope = derivative(energy_at, 1e-5);
            for (std::size_t k = 0; k < 4; ++k) {
                const std::size_t slot = attraction && k == 0 ? 4 : k;
                if (attraction && k != 0) {
                    continue;  // the same as without the attraction
                }
                worst[slot] =
                    test::worst_of(worst[slot], std::abs(-slope.values[k] - w[k](a, a)) / largest_component(w[k]));
            }
        }
    }
    // Links whose stickers lie on opposite sides of the box, so that only the minimum image joins them.
    std::size_t crossing = 0;
    for (std::uint32_t a = 0; a < 64; ++a) {
        for (const std::uint32_t b : linked.stickers.graph.partners(a)) {
            if (b != stickers::kNoMotif && b > a) {
                const std::size_t i = linked.topology.motif_sticker[a];
                const std::size_t j = linked.topology.motif_sticker[b];
                const double half = 0.5 * linked.state.box.lx;
                crossing += std::abs(linked.state.x[i] - linked.state.x[j]) > half ||
                                    std::abs(linked.state.y[i] - linked.state.y[j]) > half ||
                                    std::abs(linked.state.z[i] - linked.state.z[j]) > half
                                ? 1
                                : 0;
            }
        }
    }
    test::note(std::format("{} edges, {} across the boundary; worst relative error: WCA {:.2e}, FENE {:.2e}, bend "
                           "{:.2e}, sticker {:.2e}, WCA + attraction {:.2e} (r_c {:.6f}, {:.1e} from the nearest pair)",
                           linked.stickers.graph.edge_count(), crossing, worst[0], worst[1], worst[2], worst[3],
                           worst[4], clear.cutoff, clear.gap));
    CHECK(linked.stickers.graph.edge_count() > 20);
    CHECK(crossing > 0);
    for (const double value : worst) {
        CHECK(value < 1e-7);
    }
}

MNEMO_TEST(virial_is_symmetric_and_equals_r_times_f_with_every_kernel) {
    // Every term is torque-free, so W is symmetric up to rounding. On a cluster without periodic images
    // W = sum_i (r_i - c) (x) F_i exactly, so the virial pass must agree with the forces of every kernel, with the
    // attraction off and on.
    const Linked linked = every_term_cluster(5);
    exec::Executor executor(1);
    const stickers::StickerModel model(linked.topology, sticker_params(), backbone_params().bend);
    for (const forces::ForceFieldParams& field_params : {backbone_params(), attractive(2.5)}) {
        const char* pair = forces::has_attraction(field_params) ? "with the attraction" : "WCA only";
        std::array<stress::Tensor, 4> w{};
        {
            forces::ForceField field(linked.topology, field_params, simd::Isa::kScalar);
            w = virials(linked, field, model, executor);
        }
        stress::Tensor total;
        std::string symmetry;
        for (std::size_t k = 0; k < 4; ++k) {
            total += w[k];
            double antisymmetric = 0.0;
            for (std::size_t a = 0; a < 3; ++a) {
                for (std::size_t b = 0; b < 3; ++b) {
                    antisymmetric = test::worst_of(antisymmetric, std::abs(w[k](a, b) - w[k](b, a)));
                }
            }
            symmetry += std::format(" {} {:.1e}", kTermNames[k], antisymmetric / largest_component(w[k]));
            CHECK(antisymmetric <= 1e-13 * largest_component(w[k]));
        }
        test::note(std::format("{}: antisymmetric part / max |W|:{}", pair, symmetry));
        for (const simd::Isa isa : simd::supported_isas(simd::detect_cpu_features())) {
            forces::ForceField field(linked.topology, field_params, isa);
            core::State state = linked.state;
            (void)field.compute(state, linked.stickers.z, executor);
            (void)model.add_forces(state, linked.stickers);
            stress::Tensor r_times_f;
            for (std::size_t i = 0; i < state.size(); ++i) {
                stress::add_outer(r_times_f, state.x[i] - 15.0, state.y[i] - 15.0, state.z[i] - 15.0, state.fx[i],
                                  state.fy[i], state.fz[i]);
            }
            double difference = 0.0;
            for (std::size_t c = 0; c < 9; ++c) {
                difference = test::worst_of(difference, std::abs(r_times_f.value[c] - total.value[c]));
            }
            test::note(std::format("{}, {}: max |sum r F - W| / max |W| = {:.2e}", pair, simd::isa_name(isa),
                                   difference / largest_component(total)));
            CHECK(difference <= 1e-12 * largest_component(total));
        }
    }
}

MNEMO_TEST(backbone_virial_does_not_depend_on_thread_count) {
    const Linked linked = linked_melt();
    for (const forces::ForceFieldParams& field_params : {backbone_params(), attractive(2.5)}) {
        const auto backbone = [&](std::size_t threads) {
            exec::Executor executor(threads);
            forces::ForceField field(linked.topology, field_params, simd::best_isa(simd::detect_cpu_features()));
            core::State state = linked.state;
            (void)field.compute(state, linked.stickers.z, executor);
            return stress::backbone_virial(linked.topology, field.params(), field.neighbor_list(), state,
                                           linked.stickers.z, executor);
        };
        const stress::BackboneVirial one = backbone(1);
        const stress::BackboneVirial three = backbone(3);
        CHECK(one.wca == three.wca);
        CHECK(one.fene == three.fene);
        CHECK(one.bend == three.bend);
    }
}

MNEMO_TEST(dpd_impulse_virial_is_the_first_moment_of_the_momentum_it_moves) {
    // One DPD sweep on a cluster far from any boundary. Each pair update moves momentum dp_ij from j to i, so
    // the beads' momentum changes add up to sum_i (r_i - c) (x) m (v_i' - v_i) = sum over updates of
    // r_ij (x) dp_ij, the impulse virial, whatever the order of the sequential updates: the thermostat's part
    // of the momentum flux accounts for exactly the momentum its pair updates move.
    for (const md::DpdWeight weight : {md::DpdWeight::kStep, md::DpdWeight::kLinear}) {
        Linked linked = every_term_cluster(9);
        core::State& state = linked.state;
        md::assign_maxwell_boltzmann(state, 1.0, 1.0, 9);
        md::IntegratorParams params;
        params.gamma = 5.0;
        params.dpd_weight = weight;
        forces::NeighborList list(params.dpd_cutoff, 0.3);
        list.build(state);
        const core::State before = state;
        stress::Tensor virial;
        (void)md::dpd_sweep(state, list, params, 3, 0, &virial);
        stress::Tensor moment;
        for (std::size_t i = 0; i < state.size(); ++i) {
            stress::add_outer(moment, state.x[i] - 15.0, state.y[i] - 15.0, state.z[i] - 15.0,
                              params.mass * (state.vx[i] - before.vx[i]), params.mass * (state.vy[i] - before.vy[i]),
                              params.mass * (state.vz[i] - before.vz[i]));
        }
        double difference = 0.0;
        double antisymmetric = 0.0;
        for (std::size_t a = 0; a < 3; ++a) {
            for (std::size_t b = 0; b < 3; ++b) {
                difference = test::worst_of(difference, std::abs(moment(a, b) - virial(a, b)));
                antisymmetric = test::worst_of(antisymmetric, std::abs(virial(a, b) - virial(b, a)));
            }
        }
        test::note(std::format("{} weight: max |W_dpd| {:.3g}, max |sum r m dv - W_dpd| / max |W_dpd| {:.1e}, "
                               "antisymmetric part {:.1e}",
                               md::dpd_weight_name(weight), largest_component(virial),
                               difference / largest_component(virial), antisymmetric / largest_component(virial)));
        CHECK(largest_component(virial) > 0.01);
        CHECK(difference <= 1e-13 * largest_component(virial));
        CHECK(antisymmetric <= 1e-15 * largest_component(virial));
    }
}

MNEMO_TEST(impulse_sum_leaves_the_trajectory_alone) {
    const model::Topology topology = model::make_uniform_topology(16, {32, 4, 4});
    const auto run = [&](bool with_sum) {
        core::State state = model::make_lattice_state(topology, 0.85, 0.05, 61);
        md::assign_maxwell_boltzmann(state, 1.0, 1.0, 61);
        exec::Executor executor(2);
        md::IntegratorParams params;
        forces::ForceField field(topology, backbone_params(), simd::best_isa(simd::detect_cpu_features()),
                                 params.dpd_cutoff);
        md::Integrator integrator(field, params, 8);
        stress::ImpulseSum sum;
        if (with_sum) {
            integrator.set_impulse_sum(&sum);
        }
        const std::vector<std::uint8_t> motif_state(topology.motif_count(), 1);
        (void)integrator.prime(state, motif_state, executor);
        for (int step = 0; step < 200; ++step) {
            (void)integrator.step(state, motif_state, executor);
        }
        CHECK(sum.steps == (with_sum ? 200U : 0U));
        return state;
    };
    const core::State without = run(false);
    const core::State with = run(true);
    CHECK(with.x == without.x && with.y == without.y && with.z == without.z);
    CHECK(with.vx == without.vx && with.vy == without.vy && with.vz == without.vz);
}

MNEMO_TEST(dense_melt_has_a_stable_positive_pressure_and_no_mean_dpd_flux) {
    // 512 beads in chains of 32 at density 0.85, kT = 1, DPD (gamma 1, dt 0.005): 5 tau0 after the lattice
    // start, then 20 tau0 measured every 10 steps.
    const model::Topology topology = model::make_uniform_topology(16, {32, 4, 4});
    core::State state = model::make_lattice_state(topology, 0.85, 0.05, 31);
    md::assign_maxwell_boltzmann(state, 1.0, 1.0, 31);
    forces::ForceFieldParams field_params;
    field_params.bend = {.kappa_spacer = 0.5, .kappa_d = 1.0, .kappa_o = 3.0, .delta = 0.1};
    const md::IntegratorParams params;
    const PressureSeries series = pressure_run(topology, state, field_params, params, 1000, 4000, 10, 2);
    const double density = static_cast<double>(state.size()) / series.volume;
    std::vector<double> total;
    std::vector<double> first_half;
    std::vector<double> second_half;
    std::vector<double> dpd;
    std::vector<double> dpd_shear;
    double kinetic_identity = 0.0;
    std::array<std::vector<double>, 4> parts;  // kinetic, WCA, FENE, bend
    for (const stress::PressureParts& row : series.rows) {
        const double p = third_of_trace(row.total());
        total.push_back(p);
        (total.size() <= series.rows.size() / 2 ? first_half : second_half).push_back(p);
        dpd.push_back(third_of_trace(row.dpd));
        dpd_shear.push_back(row.dpd(0, 1));
        parts[0].push_back(third_of_trace(row.kinetic));
        parts[1].push_back(third_of_trace(row.wca));
        parts[2].push_back(third_of_trace(row.fene));
        parts[3].push_back(third_of_trace(row.bend));
        CHECK(row.dpd_steps == 10);
    }
    // The kinetic part is 2 E_kin / 3V, so it equals rho T (N - 1) / N with the temperature over 3N - 3 degrees
    // of freedom, row by row; averaged, against the mean temperature.
    const MeanError kinetic = block_mean(parts[0], 10);
    kinetic_identity = kinetic.mean / (density * series.temperature * static_cast<double>(state.size() - 1) /
                                       static_cast<double>(state.size()));
    const MeanError p = block_mean(total, 10);
    const MeanError p1 = block_mean(first_half, 5);
    const MeanError p2 = block_mean(second_half, 5);
    const MeanError mean_dpd = block_mean(dpd, 10);
    const MeanError mean_dpd_shear = block_mean(dpd_shear, 10);
    double dpd_spread = 0.0;
    for (const double value : dpd) {
        dpd_spread += value * value / static_cast<double>(dpd.size());
    }
    test::note(std::format("P = {:.4f} +- {:.4f} (halves {:.4f} +- {:.4f}, {:.4f} +- {:.4f}); kinetic {:.4f}, WCA "
                           "{:.4f}, FENE {:.4f}, bend {:.4f}, DPD {:.5f} +- {:.5f}; T {:.4f}",
                           p.mean, p.error, p1.mean, p1.error, p2.mean, p2.error, kinetic.mean,
                           block_mean(parts[1], 10).mean, block_mean(parts[2], 10).mean,
                           block_mean(parts[3], 10).mean, mean_dpd.mean, mean_dpd.error, series.temperature));
    test::note(std::format("DPD part over 10-step intervals: rms of its trace / 3 {:.4f}, mean xy {:.5f} +- {:.5f}",
                           std::sqrt(dpd_spread), mean_dpd_shear.mean, mean_dpd_shear.error));
    CHECK(p.mean > 3.0 && p.mean < 8.0);
    CHECK(std::abs(p1.mean - p2.mean) < 4.0 * std::hypot(p1.error, p2.error) + 0.02 * p.mean);
    CHECK(std::abs(kinetic_identity - 1.0) < 1e-12);
    CHECK(std::abs(mean_dpd.mean) < 0.005 * p.mean);
    CHECK(std::abs(mean_dpd_shear.mean) < 4.0 * mean_dpd_shear.error + 1e-3);
}

MNEMO_TEST(ideal_gas_pressure_is_rho_kt) {
    // No interaction at all (WCA epsilon 0, FENE k 0 with R0 out of reach, no bending) under the Langevin
    // control, which keeps 3N degrees of freedom: only the kinetic part is left, and it must average to
    // rho kT = 0.1 at density 0.1 (512 beads, 40 tau0 measured every 0.04 tau0; a friction of 10 decorrelates
    // the kinetic energy in 0.05 tau0).
    const model::Topology topology = model::make_uniform_topology(16, {32, 0, 4});
    core::State state = model::make_lattice_state(topology, 0.1, 0.05, 41);
    md::assign_maxwell_boltzmann(state, 1.0, 1.0, 41);
    forces::ForceFieldParams free;
    free.wca.epsilon = 0.0;
    free.fene.k = 0.0;
    free.fene.r0 = 1e6;
    md::IntegratorParams params;
    params.thermostat = md::Thermostat::kLangevin;
    params.gamma = 10.0;
    const PressureSeries series = pressure_run(topology, state, free, params, 200, 8000, 8, 1);
    std::vector<double> total;
    bool only_kinetic = true;
    for (const stress::PressureParts& row : series.rows) {
        total.push_back(third_of_trace(row.total()));
        only_kinetic = only_kinetic && row.wca == stress::Tensor{} && row.fene == stress::Tensor{} &&
                       row.bend == stress::Tensor{} && row.dpd == stress::Tensor{};
    }
    const MeanError p = block_mean(total, 20);
    test::note(std::format("P = {:.5f} +- {:.5f} against rho kT = 0.1 (relative {:+.2e})", p.mean, p.error,
                           p.mean / 0.1 - 1.0));
    CHECK(only_kinetic);
    CHECK(std::abs(p.mean - 0.1) < 4.0 * p.error);
    CHECK(std::abs(p.mean / 0.1 - 1.0) < 0.015);
}

MNEMO_TEST(stress_relaxation_weights_components_and_integrates) {
    // A made-up series of 400 rows 10 steps apart (dt 0.005, V = 100, kT = 2). P_xy = a(i) alone enters with
    // weight 1/5; P_xx = b(i) alone makes N_xy = N_xz = b, so it enters as 2/30; an isotropic part c(i) I cancels
    // in every component. The part without DPD is half the total, so its G is a quarter.
    analysis::StressSeries series;
    series.volume = 100.0;
    series.kt = 2.0;
    series.dt = 0.005;
    const auto a = [](std::size_t i) { return std::cos(0.1 * static_cast<double>(i)); };
    const auto b = [](std::size_t i) { return std::sin(0.05 * static_cast<double>(i)) + 0.3; };
    for (std::size_t i = 0; i < 400; ++i) {
        const double c = 5.0 + std::sin(0.7 * static_cast<double>(i));
        series.steps.push_back(1000 + 10 * i);
        series.times.push_back(0.05 * static_cast<double>(i));
        series.dpd_steps.push_back(10);
        series.pressure.push_back(c + b(i) / 3.0);
        const std::array<double, 6> p{c + b(i), c, c, a(i), 0.0, 0.0};
        series.total.push_back(p);
        series.no_dpd.push_back({0.5 * p[0], 0.5 * p[1], 0.5 * p[2], 0.5 * p[3], 0.5 * p[4], 0.5 * p[5]});
    }
    const std::vector<analysis::RelaxationRow> rows = analysis::stress_relaxation(series, 100, 400, 200);
    double worst = 0.0;
    double integral = 0.0;
    for (std::size_t k = 0; k < rows.size(); ++k) {
        const analysis::RelaxationRow& row = rows[k];
        double aa = 0.0;
        double bb = 0.0;
        for (std::size_t i = 100; i + row.lag_rows < 400; ++i) {
            aa += a(i) * a(i + row.lag_rows);
            bb += b(i) * b(i + row.lag_rows);
        }
        const auto origins = static_cast<double>(300 - row.lag_rows);
        const double expected = 50.0 * (aa / 5.0 + 2.0 * bb / 30.0) / origins;
        if (k > 0) {
            integral += 0.5 * (row.lag_time - rows[k - 1].lag_time) * (row.g + rows[k - 1].g);
        }
        worst = test::worst_of(worst, std::abs(row.g - expected) / std::abs(expected));
        worst = test::worst_of(worst, std::abs(row.g_no_dpd - 0.25 * expected) / std::abs(expected));
        CHECK(row.origins == 300 - row.lag_rows && row.lag_steps == 10 * row.lag_rows);
        CHECK_NEAR(row.lag_time, 0.05 * static_cast<double>(row.lag_rows), 1e-12);
        CHECK_NEAR(row.integral, integral, 1e-12 * (1.0 + std::abs(integral)));
    }
    // Centred: the same with a and b less their means over the stretch (c cancels either way).
    double mean_a = 0.0;
    double mean_b = 0.0;
    for (std::size_t i = 100; i < 400; ++i) {
        mean_a += a(i) / 300.0;
        mean_b += b(i) / 300.0;
    }
    double worst_centred = 0.0;
    for (const analysis::RelaxationRow& row : analysis::stress_relaxation(series, 100, 400, 200, true)) {
        double aa = 0.0;
        double bb = 0.0;
        for (std::size_t i = 100; i + row.lag_rows < 400; ++i) {
            aa += (a(i) - mean_a) * (a(i + row.lag_rows) - mean_a);
            bb += (b(i) - mean_b) * (b(i + row.lag_rows) - mean_b);
        }
        const double expected = 50.0 * (aa / 5.0 + 2.0 * bb / 30.0) / static_cast<double>(300 - row.lag_rows);
        worst_centred = test::worst_of(worst_centred, std::abs(row.g - expected) / (1.0 + std::abs(expected)));
    }
    test::note(std::format("{} lags up to {} rows; worst relative error of G {:.1e}, centred {:.1e}", rows.size(),
                           rows.back().lag_rows, worst, worst_centred));
    CHECK(worst < 1e-12);
    CHECK(worst_centred < 1e-12);
    // Lags 0..128, then 135, 142, 150, 158, 166, 175, 184, 194 and the last, 200.
    CHECK(rows.size() == 138 && rows.back().lag_rows == 200 && rows[130].lag_rows == 142);
    series.steps[250] += 1;
    CHECK_THROWS((void)analysis::stress_relaxation(series, 100, 400, 50), std::invalid_argument);
    CHECK_THROWS((void)analysis::stress_relaxation(series, 300, 400, 100), std::invalid_argument);
}

MNEMO_TEST(stress_rows_do_not_depend_on_thread_count) {
    // 300 steps of 512 beads with stickers that react often, a stress row every 10 steps: stress.mnm with 1 and
    // with 3 threads, record for record.
    const test::TempDir dir("stress_threads");
    const auto run = [&](std::size_t threads) {
        cli::Options options;
        options.command = cli::Command::kRun;
        options.system.chains = 16;
        options.force_field.bend = {.kappa_spacer = 0.5, .kappa_d = 1.0, .kappa_o = 3.0, .delta = 0.1};
        options.stickers.bond_rate = 20.0;
        options.stickers.switch_rate = 2.0;
        options.stickers.dg0 = -0.5;
        options.steps = 300;
        options.traj_every = 0;
        options.stress_every = 10;
        options.threads = threads;
        options.out_dir = (dir.path() / std::format("t{}", threads)).string();
        options.quiet = true;
        CHECK(app::run_md(options) == 0);
        std::vector<io::Bytes> blocks;
        io::RecordReader reader(dir.path() / std::format("t{}", threads) / "stress.mnm");
        while (std::optional<io::Record> record = reader.next()) {
            if (record->kind == io::RecordKind::kEnergy) {
                blocks.push_back(std::move(record->payload));
            }
        }
        return blocks;
    };
    const std::vector<io::Bytes> one = run(1);
    const std::vector<io::Bytes> three = run(3);
    CHECK(!one.empty());
    CHECK(one == three);
}

MNEMO_TEST(analyze_writes_stress_relaxation_of_a_run_without_frames) {
    // A short melt with stress rows every 5 steps and no trajectory: -analyze writes stress_acf.csv alone.
    const test::TempDir dir("stress_analyze");
    cli::Options run;
    run.command = cli::Command::kRun;
    run.system.chains = 16;
    run.stickers.enabled = false;
    run.steps = 400;
    run.thermo_every = 100;
    run.traj_every = 0;
    run.stress_every = 5;
    run.out_dir = (dir.path() / "run").string();
    run.quiet = true;
    CHECK(app::run_md(run) == 0);
    cli::Options analyze;
    analyze.command = cli::Command::kAnalyze;
    analyze.analyze_dir = run.out_dir;
    analyze.out_dir = (dir.path() / "analysis").string();
    analyze.stress_lag = 0.5;
    analyze.quiet = true;
    CHECK(app::run_analyze(analyze) == 0);
    std::ifstream in(dir.path() / "analysis" / "stress_acf.csv");
    std::vector<std::string> lines;
    for (std::string line; std::getline(in, line);) {
        lines.push_back(line);
    }
    CHECK(lines.size() == 1 + 21);  // lags of 0..20 rows of 5 steps: up to 0.5 tau0
    CHECK(lines.front() == "lag_steps,lag_time,origins,g,integral,g_no_dpd,integral_no_dpd");
    CHECK(lines[1].starts_with("0,0,80,"));  // rows 1..80: the run's first row averages no DPD step
    CHECK(!std::filesystem::exists(dir.path() / "analysis" / "order.csv"));
    // Skipping all but two rows leaves too few for G(t): a note, no table, and no error.
    analyze.stress_skip = 1.97;
    analyze.out_dir = (dir.path() / "short").string();
    CHECK(app::run_analyze(analyze) == 0);
    CHECK(!std::filesystem::exists(dir.path() / "short" / "stress_acf.csv"));
}

}  // namespace mnemo

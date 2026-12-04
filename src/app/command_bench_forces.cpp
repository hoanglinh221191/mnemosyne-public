// -bench-forces: times the backbone force evaluation on a lattice start for each requested SIMD path,
// and checks every path against the scalar reference on the same configuration.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <vector>

#include "app/commands.hpp"
#include "cli/parse_arguments.hpp"
#include "core/output.hpp"
#include "core/state.hpp"
#include "exec/executor.hpp"
#include "forces/force_field.hpp"
#include "model/lattice_init.hpp"
#include "model/topology.hpp"
#include "simd/isa.hpp"

namespace mnemo::app {
namespace {

// Pairs closer than `cutoff`, each counted once.
std::size_t pairs_within(const core::State& state, const forces::NeighborList& list, double cutoff) {
    const core::Box& box = state.box;
    const double cutoff2 = cutoff * cutoff;
    std::size_t pairs = 0;
    for (std::size_t i = 0; i < state.size(); ++i) {
        for (std::uint32_t k = list.offsets()[i]; k < list.offsets()[i + 1]; ++k) {
            const std::size_t j = list.neighbors()[k];
            if (j <= i) {
                continue;
            }
            const double dx = core::minimum_image(state.x[i] - state.x[j], box.lx, box.inv_lx);
            const double dy = core::minimum_image(state.y[i] - state.y[j], box.ly, box.inv_ly);
            const double dz = core::minimum_image(state.z[i] - state.z[j], box.lz, box.inv_lz);
            pairs += dx * dx + dy * dy + dz * dz < cutoff2 ? 1 : 0;
        }
    }
    return pairs;
}

double max_abs_force(const core::State& state) {
    double largest = 0.0;
    for (std::size_t i = 0; i < state.size(); ++i) {
        largest = std::max({largest, std::abs(state.fx[i]), std::abs(state.fy[i]), std::abs(state.fz[i])});
    }
    return largest;
}

double max_force_difference(const core::State& a, const core::State& b) {
    double largest = 0.0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        largest = std::max({largest, std::abs(a.fx[i] - b.fx[i]), std::abs(a.fy[i] - b.fy[i]),
                            std::abs(a.fz[i] - b.fz[i])});
    }
    return largest;
}

std::vector<simd::Isa> requested_isas(std::string_view name, const simd::CpuFeatures& features) {
    if (name == "all") {
        return simd::supported_isas(features);
    }
    return {simd::resolve_isa(name, features)};
}

}  // namespace

int run_bench_forces(const cli::Options& options) {
    const simd::CpuFeatures features = simd::detect_cpu_features();
    const std::vector<simd::Isa> isas = requested_isas(options.simd, features);
    const cli::SystemOptions& system = options.system;
    const model::Topology topology = model::make_uniform_topology(
        system.chains, model::ChainSpec{system.beads_per_chain, system.motifs_per_chain, system.motif_length});
    const core::State start = model::make_lattice_state(topology, system.density, system.jitter, options.seed);
    const std::vector<std::uint8_t> motif_state(topology.motif_count(), 0);
    exec::Executor executor(options.threads);

    print_text(stdout, cli::format_arg_file(options));
    const auto beads = static_cast<double>(start.size());
    print_line("# system: {} chains x {} beads = {} beads, cubic box {:.4f}, density {:.4f}", system.chains,
               system.beads_per_chain, start.size(), start.box.lx, beads / start.box.volume());

    core::State reference = start;
    forces::ForceField reference_field(topology, options.force_field, simd::Isa::kScalar);
    const forces::EnergyTerms reference_energy = reference_field.compute(reference, motif_state, executor);
    const forces::NeighborList& list = reference_field.neighbor_list();
    print_line("# neighbour list: {:.2f} entries per bead within {:.4f}; {:.2f} WCA pairs per bead",
               static_cast<double>(list.neighbors().size()) / beads, list.cutoff() + list.skin(),
               static_cast<double>(pairs_within(reference, list, list.cutoff())) / beads);
    print_line("# energy per bead: wca {:.6f}  fene {:.6f}  bend {:.6f}", reference_energy.wca / beads,
               reference_energy.fene / beads, reference_energy.bend / beads);
    print_line("# {} evaluations per path on {} thread(s); positions stay fixed, so the list is built once",
               options.evaluations, executor.size());
    print_line("{:<8} {:>12} {:>12} {:>16} {:>12}", "simd", "us/eval", "ns/bead", "max|dF|/max|F|", "|dE|/|E|");

    const double force_scale = std::max(max_abs_force(reference), 1e-300);
    const double energy_scale = std::max(std::abs(reference_energy.total()), 1e-300);
    for (const simd::Isa isa : isas) {
        core::State state = start;
        forces::ForceField field(topology, options.force_field, isa);
        forces::EnergyTerms energy = field.compute(state, motif_state, executor);
        const auto begin = std::chrono::steady_clock::now();
        for (std::size_t evaluation = 0; evaluation < options.evaluations; ++evaluation) {
            energy = field.compute(state, motif_state, executor);
        }
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
        const double microseconds = 1e6 * seconds / static_cast<double>(options.evaluations);
        print_line("{:<8} {:>12.2f} {:>12.2f} {:>16.3e} {:>12.3e}", simd::isa_name(isa), microseconds,
                   1e3 * microseconds / beads, max_force_difference(state, reference) / force_scale,
                   std::abs(energy.total() - reference_energy.total()) / energy_scale);
    }
    return 0;
}

}  // namespace mnemo::app

#include "app/run_start.hpp"

#include <cmath>
#include <format>
#include <stdexcept>

#include "model/gas_init.hpp"
#include "model/lattice_init.hpp"
#include "model/slab_init.hpp"

namespace mnemo::app {

core::Box run_box(std::size_t beads, const cli::SystemOptions& system) {
    if (!(system.density > 0.0) || !(system.box_ratio > 0.0)) {
        throw std::invalid_argument("-density and -box-ratio must be positive");
    }
    const double edge = std::cbrt(static_cast<double>(beads) / (system.density * system.box_ratio));
    return core::Box::orthorhombic(edge, edge, system.box_ratio * edge);
}

void require_run_box(const core::Box& box, std::size_t beads, const cli::SystemOptions& system,
                     std::string_view source, const md::StepStrain& strain) {
    const core::Box unstrained = run_box(beads, system);
    const core::Box expected = strain.active() ? md::strained_box(unstrained, strain) : unstrained;
    const bool fits = std::abs(box.lx - expected.lx) <= 1e-12 * expected.lx &&
                      std::abs(box.ly - expected.ly) <= 1e-12 * expected.ly &&
                      std::abs(box.lz - expected.lz) <= 1e-12 * expected.lz;
    if (!fits) {
        throw std::runtime_error(std::format(
            "{} has a box of {:.6g} x {:.6g} x {:.6g}, but -density {} and -box-ratio {}{} give {:.6g} x {:.6g} x "
            "{:.6g}",
            source, box.lx, box.ly, box.lz, system.density, system.box_ratio,
            strain.active() ? std::format(" with the step strain {} along {}", strain.hencky, "xyz"[strain.axis])
                            : std::string(),
            expected.lx, expected.ly, expected.lz));
    }
}

LongestBonds longest_bonds(const model::Topology& topology, const core::State& state,
                           const stickers::StickerGraph* graph) {
    const core::Box& box = state.box;
    const auto separation = [&](std::size_t i, std::size_t j) {
        const double dx = core::minimum_image(state.x[j] - state.x[i], box.lx, box.inv_lx);
        const double dy = core::minimum_image(state.y[j] - state.y[i], box.ly, box.inv_ly);
        const double dz = core::minimum_image(state.z[j] - state.z[i], box.lz, box.inv_lz);
        return std::sqrt(dx * dx + dy * dy + dz * dz);
    };
    LongestBonds longest;
    for (std::size_t c = 0; c < topology.chain_count; ++c) {
        for (std::size_t i = topology.chain_begin[c]; i + 1 < topology.chain_begin[c + 1]; ++i) {
            if (const double b = separation(i, i + 1); b > longest.fene) {
                longest.fene = b;
                longest.fene_bead = i;
            }
        }
    }
    if (graph != nullptr) {
        for (std::uint32_t a = 0; a < graph->motif_count(); ++a) {
            for (const std::uint32_t b : graph->partners(a)) {
                if (b == stickers::kNoMotif || b < a) {
                    continue;
                }
                if (const double r = separation(topology.motif_sticker[a], topology.motif_sticker[b]);
                    r > longest.tether) {
                    longest.tether = r;
                    longest.tether_a = a;
                    longest.tether_b = b;
                }
            }
        }
    }
    return longest;
}

void require_strained_bonds_fit(const LongestBonds& bonds, double fene_r0, double link_r0, bool stickers) {
    if (!(bonds.fene < fene_r0)) {
        throw std::runtime_error(std::format(
            "the step strain stretches the FENE bond of beads {} and {} to {:.6g}, at or beyond R0 = {}: the branch "
            "does not start (leave its pair out)",
            bonds.fene_bead, bonds.fene_bead + 1, bonds.fene, fene_r0));
    }
    if (stickers && !(bonds.tether < link_r0)) {
        throw std::runtime_error(std::format(
            "the step strain stretches the sticker tether of motifs {} and {} to {:.6g}, at or beyond R_link = {}: the "
            "branch does not start (leave its pair out)",
            bonds.tether_a, bonds.tether_b, bonds.tether, link_r0));
    }
}

core::State start_state(const model::Topology& topology, const cli::SystemOptions& system, std::uint64_t seed) {
    if (system.start == cli::Start::kSlab) {
        return model::make_slab_state(topology, run_box(topology.bead_count(), system), system.slab_density,
                                      system.jitter, seed);
    }
    if (system.start == cli::Start::kDrop) {
        if (system.box_ratio != 1.0) {
            throw std::invalid_argument(
                std::format("-start=drop needs a cubic box, not -box-ratio {}", system.box_ratio));
        }
        return model::make_drop_state(topology, run_box(topology.bead_count(), system), system.slab_density,
                                      system.jitter, seed);
    }
    if (system.box_ratio != 1.0) {
        throw std::invalid_argument(std::format(
            "-box-ratio {} needs -start=slab: the lattice and gas starts fill a cube", system.box_ratio));
    }
    return system.start == cli::Start::kGas ? model::make_gas_state(topology, system.density, seed)
                                            : model::make_lattice_state(topology, system.density, system.jitter, seed);
}

}  // namespace mnemo::app

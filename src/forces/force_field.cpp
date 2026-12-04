#include "forces/force_field.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <limits>
#include <stdexcept>
#include <string>

#include "forces/bend.hpp"

namespace mnemo::forces {
namespace {

void require(bool condition, const char* message) {
    if (!condition) {
        throw std::invalid_argument(message);
    }
}

const ForceFieldParams& validated(const ForceFieldParams& params) {
    validate(params);
    return params;
}

void clear_forces(core::State& state, std::size_t first, std::size_t last) noexcept {
    for (std::size_t i = first; i < last; ++i) {
        state.fx[i] = 0.0;
        state.fy[i] = 0.0;
        state.fz[i] = 0.0;
    }
}

template <class Copy>
void keep_forces(const core::State& state, Copy& copy, std::size_t first, std::size_t last) noexcept {
    for (std::size_t i = first; i < last; ++i) {
        copy.x[i] = state.fx[i];
        copy.y[i] = state.fy[i];
        copy.z[i] = state.fz[i];
    }
}

template <class Copy>
void restore_forces(const Copy& copy, core::State& state, std::size_t first, std::size_t last) noexcept {
    for (std::size_t i = first; i < last; ++i) {
        state.fx[i] = copy.x[i];
        state.fy[i] = copy.y[i];
        state.fz[i] = copy.z[i];
    }
}

std::uint32_t first_nonfinite_force(const core::State& state, std::size_t first, std::size_t last) noexcept {
    for (std::size_t i = first; i < last; ++i) {
        if (!std::isfinite(state.fx[i]) || !std::isfinite(state.fy[i]) || !std::isfinite(state.fz[i])) {
            return static_cast<std::uint32_t>(i);
        }
    }
    return ForceField::kNoBead;
}

bool finite(const EnergyTerms& energy) noexcept {
    return std::isfinite(energy.wca) && std::isfinite(energy.fene) && std::isfinite(energy.bend);
}

// Error text for a non-finite force or energy: the bead and its nearest listed neighbour, which tells
// an overlap (distance 0) from a blown-up step (non-finite positions).
std::string describe_nonfinite(const core::State& state, const NeighborList& list, std::uint32_t bead,
                               const EnergyTerms& energy) {
    const std::string energies =
        std::format("energy terms wca {:.6g}, fene {:.6g}, bend {:.6g}", energy.wca, energy.fene, energy.bend);
    if (bead == ForceField::kNoBead) {
        return std::format("non-finite energy ({})", energies);
    }
    if (!std::isfinite(state.x[bead]) || !std::isfinite(state.y[bead]) || !std::isfinite(state.z[bead])) {
        return std::format("bead {} has a non-finite position: the run blew up ({})", bead, energies);
    }
    const core::Box& box = state.box;
    double nearest = std::numeric_limits<double>::infinity();
    std::uint32_t partner = bead;
    for (std::uint32_t k = list.offsets()[bead]; k < list.offsets()[bead + 1]; ++k) {
        const std::uint32_t j = list.neighbors()[k];
        const double dx = core::minimum_image(state.x[bead] - state.x[j], box.lx, box.inv_lx);
        const double dy = core::minimum_image(state.y[bead] - state.y[j], box.ly, box.inv_ly);
        const double dz = core::minimum_image(state.z[bead] - state.z[j], box.lz, box.inv_lz);
        const double distance = std::sqrt(dx * dx + dy * dy + dz * dz);
        if (distance < nearest) {
            nearest = distance;
            partner = j;
        }
    }
    return std::format("non-finite force on bead {}; the nearest listed bead, {}, is {:.6g} sigma away "
                       "(overlapping beads, or a step that blew up; {})",
                       bead, partner, nearest, energies);
}

}  // namespace

void validate(const ForceFieldParams& params) {
    const auto finite = [](double value) { return std::isfinite(value); };
    require(params.wca.sigma > 0.0 && finite(params.wca.sigma), "WCA sigma must be positive");
    require(params.wca.epsilon >= 0.0 && finite(params.wca.epsilon), "WCA epsilon must be non-negative");
    require(params.fene.k >= 0.0 && finite(params.fene.k), "FENE k must be non-negative");
    require(params.fene.r0 > 0.0 && finite(params.fene.r0), "FENE R0 must be positive");
    require(finite(params.bend.kappa_spacer) && finite(params.bend.kappa_d) && finite(params.bend.kappa_o),
            "bending constants must be finite");
    require(params.bend.delta >= 0.0 && finite(params.bend.delta), "bend delta must be non-negative");
    require(params.neighbor_skin >= 0.0 && finite(params.neighbor_skin), "neighbour skin must be non-negative");
    require(params.attraction.lambda >= 0.0 && finite(params.attraction.lambda),
            "the attraction's lambda must be non-negative");
    require(params.attraction.lambda == 0.0 ||
                (finite(params.attraction.cutoff) && params.attraction.cutoff > wca_cutoff(params.wca)),
            "the attraction's cutoff must lie beyond the WCA core, 2^(1/6) sigma");
}

ForceField::ForceField(const model::Topology& topology, const ForceFieldParams& params, simd::Isa isa,
                       double minimum_list_cutoff)
    : topology_(topology),
      params_(validated(params)),
      isa_(isa),
      wca_kernel_(nonbonded_kernel_for(params_, isa)),
      neighbors_(std::max(nonbonded_cutoff(params_), minimum_list_cutoff), params_.neighbor_skin),
      blocks_(std::min(kMaxBlocks, topology.chain_count)),
      block_energy_(blocks_),
      block_overstretch_(blocks_),
      block_bad_bead_(blocks_, kNoBead) {
    if (topology.chain_count == 0) {
        throw std::invalid_argument("the topology has no chain");
    }
    if (!simd::supports(simd::detect_cpu_features(), isa)) {
        throw std::invalid_argument(std::format("this CPU does not support the {} kernels", simd::isa_name(isa)));
    }
    for (ForceCopy* copy : {&wca_fene_forces_, &backbone_forces_}) {
        copy->x.assign(topology.bead_count(), 0.0);
        copy->y.assign(topology.bead_count(), 0.0);
        copy->z.assign(topology.bead_count(), 0.0);
    }
}

EnergyTerms ForceField::compute(core::State& state, std::span<const std::uint8_t> motif_state,
                                exec::Executor& executor) {
    if (state.size() != topology_.bead_count()) {
        throw std::invalid_argument(
            std::format("the state has {} beads but the topology {}", state.size(), topology_.bead_count()));
    }
    if (motif_state.size() != topology_.motif_count()) {
        throw std::invalid_argument(std::format("{} motif states given for {} motifs", motif_state.size(),
                                                topology_.motif_count()));
    }
    refresh_neighbor_list(state);

    // A block owns whole chains, and every force it writes lands on its own beads: WCA stores the
    // force of each own bead, FENE and bending add only within own chains. With epsilon = 0 the WCA
    // kernel is skipped, so that coinciding beads cannot turn 0 * (1/0) into NaN.
    executor.for_blocks(topology_.chain_count, blocks_,
                        [&](std::size_t chain_first, std::size_t chain_last, std::size_t block) {
                            const std::size_t bead_first = topology_.chain_begin[chain_first];
                            const std::size_t bead_last = topology_.chain_begin[chain_last];
                            EnergyTerms energy;
                            if (params_.wca.epsilon == 0.0) {
                                clear_forces(state, bead_first, bead_last);
                            } else {
                                energy.wca =
                                    wca_kernel_(wca_args(state, neighbors_, params_, bead_first, bead_last));
                            }
                            FeneOverstretch overstretch;
                            energy.fene = add_fene_forces(topology_, state, params_.fene, chain_first,
                                                          chain_last, overstretch);
                            keep_forces(state, wca_fene_forces_, bead_first, bead_last);
                            energy.bend = add_bend_forces(topology_, state, params_.bend, motif_state,
                                                          chain_first, chain_last);
                            keep_forces(state, backbone_forces_, bead_first, bead_last);
                            block_energy_[block] = energy;
                            block_overstretch_[block] = overstretch;
                            block_bad_bead_[block] = first_nonfinite_force(state, bead_first, bead_last);
                        });

    EnergyTerms total;
    for (std::size_t block = 0; block < blocks_; ++block) {
        if (block_bad_bead_[block] != kNoBead || !finite(block_energy_[block])) {
            throw std::domain_error(
                describe_nonfinite(state, neighbors_, block_bad_bead_[block], block_energy_[block]));
        }
        const FeneOverstretch& overstretch = block_overstretch_[block];
        if (overstretch.found) {
            throw std::domain_error(std::format("FENE bond {}-{} is {:.6g} long, at or beyond R0 = {:.6g}",
                                                overstretch.bead, overstretch.bead + 1, overstretch.length,
                                                params_.fene.r0));
        }
        total.wca += block_energy_[block].wca;
        total.fene += block_energy_[block].fene;
        total.bend += block_energy_[block].bend;
    }
    last_energy_ = total;
    return total;
}

EnergyTerms ForceField::reset_forces(core::State& state, std::span<const std::uint8_t> motif_state,
                                     bool motif_states_changed, exec::Executor& executor) {
    if (motif_state.size() != topology_.motif_count()) {
        throw std::invalid_argument(std::format("{} motif states given for {} motifs", motif_state.size(),
                                                topology_.motif_count()));
    }
    // The same blocks, and per bead the same operations in the same order, as compute().
    executor.for_blocks(topology_.chain_count, blocks_,
                        [&](std::size_t chain_first, std::size_t chain_last, std::size_t block) {
                            const std::size_t bead_first = topology_.chain_begin[chain_first];
                            const std::size_t bead_last = topology_.chain_begin[chain_last];
                            if (!motif_states_changed) {
                                restore_forces(backbone_forces_, state, bead_first, bead_last);
                                return;
                            }
                            restore_forces(wca_fene_forces_, state, bead_first, bead_last);
                            block_energy_[block].bend = add_bend_forces(topology_, state, params_.bend, motif_state,
                                                                        chain_first, chain_last);
                            keep_forces(state, backbone_forces_, bead_first, bead_last);
                        });
    if (motif_states_changed) {
        double bend = 0.0;
        for (std::size_t block = 0; block < blocks_; ++block) {
            bend += block_energy_[block].bend;
        }
        if (!std::isfinite(bend)) {
            throw std::domain_error(std::format("non-finite bending energy {:.6g} after a motif switch", bend));
        }
        last_energy_.bend = bend;
    }
    return last_energy_;
}

void ForceField::refresh_neighbor_list(const core::State& state) {
    if (neighbors_.needs_rebuild(state)) {
        neighbors_.build(state);
    }
}

}  // namespace mnemo::forces

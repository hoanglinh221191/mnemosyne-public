#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "core/box.hpp"
#include "forces/params.hpp"
#include "model/topology.hpp"
#include "stickers/params.hpp"

namespace mnemo::validate {

using Vec = std::array<double, 3>;

// One chain type carrying a single motif, as the molecules of tests T4-T6 are: its bead count, which beads
// the motif owns, and the motif's first, last and sticker beads (indices within the molecule).
struct MoleculeShape {
    std::size_t beads = 0;
    std::vector<std::uint8_t> in_motif;
    std::size_t first = 0;
    std::size_t last = 0;
    std::size_t sticker = 0;
};

// The shape of one chain of `spec`, which must hold exactly one motif.
[[nodiscard]] MoleculeShape molecule_shape(const model::ChainSpec& spec);

// The Hamiltonian of plan v02 written out a second time, term by term from the formulas stated in
// forces/params.hpp and stickers/params.hpp, for the reference integrals of tests T4-T6. It shares no code
// with the force field or the sticker terms, so integrals built on it check them independently; a unit test
// compares the two on random configurations. Energies are +infinity outside a term's domain (a bond at R0,
// a sticker pair at R_link).
struct ReferenceModel {
    forces::ForceFieldParams backbone{};
    stickers::StickerParams stickers{};
    double kt = 1.0;
    MoleculeShape shape{};
};

// Inside one molecule: FENE bonds, WCA between every pair of its beads (bonded pairs too) and bending, with
// kappa_motif on the motif's beads and kappa_spacer elsewhere. Positions need no minimum image.
[[nodiscard]] double intramolecular_energy(const ReferenceModel& model, std::span<const Vec> x, double kappa_motif);

// The motif's bending shape factor: the sum over the bend angles centred on its beads of 1 - t.t, so that
// its bending energy is kappa times this.
[[nodiscard]] double motif_bend_shape(const ReferenceModel& model, std::span<const Vec> x);

// WCA between every bead of molecule a and every bead of molecule b, by the minimum image when box is given.
[[nodiscard]] double wca_between(const ReferenceModel& model, std::span<const Vec> a, std::span<const Vec> b,
                                 const core::Box* box);

// An edge between the motifs of molecules a and b in states z_a and z_b: U_link + g_bind - eps w A.
[[nodiscard]] double edge_energy(const ReferenceModel& model, std::span<const Vec> a, std::span<const Vec> b,
                                 std::uint8_t z_a, std::uint8_t z_b, const core::Box* box);

// U_3 of the motif of `centre` with partners `left` and `right`, all three O: -eps3 + kappa_s (1 + e_l . e_r).
[[nodiscard]] double triplet_energy(const ReferenceModel& model, std::span<const Vec> centre,
                                    std::span<const Vec> left, std::span<const Vec> right, const core::Box* box);

// -e_l . e_r with plain unit vectors from the centre's sticker to its partners' (1 for a straight ladder), as
// the ladder analysis measures it.
[[nodiscard]] double straightness(const ReferenceModel& model, std::span<const Vec> centre,
                                  std::span<const Vec> left, std::span<const Vec> right, const core::Box* box);

}  // namespace mnemo::validate

#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>

#include "io/frame_codec.hpp"
#include "model/topology.hpp"

namespace mnemo::analysis {

// The sticker slots of one frame. A motif's sticker has two slots and an edge fills one at each end, so the
// fraction of free slots is 1 - edges / motifs: P_u, the unbound fraction of the trap model of condensate aging
// (Takaki, Jawerth, Popovic and Juelicher, PRX Life 1, 013006, 2023), whose Maxwell time is tau_c = eta_0 /
// (G_0 P_u). The motif fractions with no, one and two partners refine it. The window fractions count the slots
// of the stickers in the dense and dilute windows of the density profile: in a slab the dilute phase, whose
// stickers are mostly free, would otherwise weigh on P_u. NaN where there is nothing to count: a frame without
// a graph, without a slab, or a window without a sticker.
struct NetworkRow {
    std::uint64_t step = 0;
    double time = 0.0;
    std::size_t edges = 0;
    double free_slots = std::numeric_limits<double>::quiet_NaN();
    double unbound = std::numeric_limits<double>::quiet_NaN();  // motifs with no partner
    double one_partner = std::numeric_limits<double>::quiet_NaN();
    double two_partners = std::numeric_limits<double>::quiet_NaN();
    double dense_free_slots = std::numeric_limits<double>::quiet_NaN();
    double dilute_free_slots = std::numeric_limits<double>::quiet_NaN();
};

// windows: each bead's window in this frame (DensityProfile::add), or empty when the frame holds no slab.
[[nodiscard]] NetworkRow network_of_frame(const model::Topology& topology, const io::Frame& frame,
                                          std::span<const std::uint8_t> windows);

}  // namespace mnemo::analysis

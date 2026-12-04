#include "analysis/network.hpp"

#include <array>
#include <stdexcept>
#include <vector>

#include "analysis/density_profile.hpp"

namespace mnemo::analysis {

NetworkRow network_of_frame(const model::Topology& topology, const io::Frame& frame,
                            std::span<const std::uint8_t> windows) {
    NetworkRow row;
    row.step = frame.step;
    row.time = frame.time;
    const std::size_t motifs = topology.motif_count();
    if (!frame.has_graph || motifs == 0) {
        return row;
    }
    if (frame.graph.z.size() != motifs) {
        throw std::invalid_argument("a frame's graph does not have the topology's motif count");
    }
    if (!windows.empty() && windows.size() != topology.bead_count()) {
        throw std::invalid_argument("the windows of a frame do not have the topology's bead count");
    }
    std::vector<std::uint8_t> partners(motifs, 0);
    for (const std::array<std::uint32_t, 2>& edge : frame.graph.edges) {
        ++partners[edge[0]];
        ++partners[edge[1]];
    }
    row.edges = frame.graph.edges.size();
    std::array<std::size_t, 3> by_partners{};
    std::array<std::size_t, 2> stickers{};    // dense, dilute window
    std::array<std::size_t, 2> free_slots{};  // the same
    for (std::size_t m = 0; m < motifs; ++m) {
        const std::uint8_t count = partners[m];
        ++by_partners[count < 2 ? count : 2];
        if (!windows.empty()) {
            const std::uint8_t window = windows[topology.motif_sticker[m]];
            if (window == kDenseWindow || window == kDiluteWindow) {
                const std::size_t k = window == kDenseWindow ? 0 : 1;
                ++stickers[k];
                free_slots[k] += count < 2 ? 2U - count : 0U;
            }
        }
    }
    const auto fraction = [](std::size_t part, std::size_t whole) {
        return whole == 0 ? std::numeric_limits<double>::quiet_NaN()
                          : static_cast<double>(part) / static_cast<double>(whole);
    };
    row.free_slots = 1.0 - static_cast<double>(row.edges) / static_cast<double>(motifs);
    row.unbound = fraction(by_partners[0], motifs);
    row.one_partner = fraction(by_partners[1], motifs);
    row.two_partners = fraction(by_partners[2], motifs);
    if (!windows.empty()) {
        row.dense_free_slots = fraction(free_slots[0], 2 * stickers[0]);
        row.dilute_free_slots = fraction(free_slots[1], 2 * stickers[1]);
    }
    return row;
}

}  // namespace mnemo::analysis

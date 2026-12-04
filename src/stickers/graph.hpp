#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace mnemo::stickers {

inline constexpr std::uint32_t kNoMotif = 0xFFFFFFFFU;

// The sticker graph G: an unlabelled simple graph on motifs in which every motif has at most two
// partners. A motif's two partner slots are kept sorted with an empty slot last, so a graph has one
// representation whatever the order in which its edges were made.
class StickerGraph {
public:
    explicit StickerGraph(std::size_t motifs = 0);

    [[nodiscard]] std::size_t motif_count() const noexcept { return partners_.size(); }
    [[nodiscard]] std::size_t edge_count() const noexcept { return edges_; }
    [[nodiscard]] const std::array<std::uint32_t, 2>& partners(std::uint32_t a) const noexcept {
        return partners_[a];
    }
    [[nodiscard]] unsigned degree(std::uint32_t a) const noexcept;
    [[nodiscard]] bool has_edge(std::uint32_t a, std::uint32_t b) const noexcept;
    // a != b, not linked yet, and both with a free slot.
    [[nodiscard]] bool can_link(std::uint32_t a, std::uint32_t b) const noexcept;

    // Throw std::logic_error unless can_link(a, b), respectively has_edge(a, b).
    void link(std::uint32_t a, std::uint32_t b);
    void unlink(std::uint32_t a, std::uint32_t b);

    // Empty when every partner slot is mutual, sorted, in range and free of self links and repeats, and
    // the edge count matches; otherwise the first problem found.
    [[nodiscard]] std::string check() const;

private:
    void insert(std::uint32_t a, std::uint32_t b) noexcept;
    void erase(std::uint32_t a, std::uint32_t b) noexcept;

    std::vector<std::array<std::uint32_t, 2>> partners_;
    std::size_t edges_ = 0;
};

// What the reaction step changes: the graph and the motif states.
struct StickerState {
    StickerGraph graph;
    std::vector<std::uint8_t> z;  // 0 = D, 1 = O
};

// No edges, every motif D.
[[nodiscard]] StickerState make_sticker_state(std::size_t motifs);

}  // namespace mnemo::stickers

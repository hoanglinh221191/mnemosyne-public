#include "stickers/graph.hpp"

#include <format>
#include <stdexcept>
#include <utility>

namespace mnemo::stickers {

StickerGraph::StickerGraph(std::size_t motifs) : partners_(motifs, {kNoMotif, kNoMotif}) {}

unsigned StickerGraph::degree(std::uint32_t a) const noexcept {
    const std::array<std::uint32_t, 2>& slots = partners_[a];
    return (slots[0] != kNoMotif ? 1U : 0U) + (slots[1] != kNoMotif ? 1U : 0U);
}

bool StickerGraph::has_edge(std::uint32_t a, std::uint32_t b) const noexcept {
    if (a == b || b == kNoMotif || a >= partners_.size()) {
        return false;
    }
    const std::array<std::uint32_t, 2>& slots = partners_[a];
    return slots[0] == b || slots[1] == b;
}

bool StickerGraph::can_link(std::uint32_t a, std::uint32_t b) const noexcept {
    return a != b && a < partners_.size() && b < partners_.size() && !has_edge(a, b) && degree(a) < 2 &&
           degree(b) < 2;
}

void StickerGraph::link(std::uint32_t a, std::uint32_t b) {
    if (!can_link(a, b)) {
        throw std::logic_error(std::format("motifs {} and {} cannot be linked", a, b));
    }
    insert(a, b);
    insert(b, a);
    ++edges_;
}

void StickerGraph::unlink(std::uint32_t a, std::uint32_t b) {
    if (!has_edge(a, b)) {
        throw std::logic_error(std::format("motifs {} and {} are not linked", a, b));
    }
    erase(a, b);
    erase(b, a);
    --edges_;
}

void StickerGraph::insert(std::uint32_t a, std::uint32_t b) noexcept {
    std::array<std::uint32_t, 2>& slots = partners_[a];
    if (slots[0] == kNoMotif) {
        slots[0] = b;
    } else {
        slots[1] = b;
        if (slots[1] < slots[0]) {
            std::swap(slots[0], slots[1]);
        }
    }
}

void StickerGraph::erase(std::uint32_t a, std::uint32_t b) noexcept {
    std::array<std::uint32_t, 2>& slots = partners_[a];
    if (slots[0] == b) {
        slots[0] = slots[1];
        slots[1] = kNoMotif;
    } else if (slots[1] == b) {
        slots[1] = kNoMotif;
    }
}

std::string StickerGraph::check() const {
    std::size_t half_edges = 0;
    for (std::uint32_t a = 0; a < partners_.size(); ++a) {
        const std::array<std::uint32_t, 2>& slots = partners_[a];
        if (slots[0] == kNoMotif && slots[1] != kNoMotif) {
            return std::format("motif {}: a partner after an empty slot", a);
        }
        if (slots[1] != kNoMotif && !(slots[0] < slots[1])) {
            return std::format("motif {}: partners {} and {} are not sorted or repeat", a, slots[0], slots[1]);
        }
        for (const std::uint32_t b : slots) {
            if (b == kNoMotif) {
                continue;
            }
            if (b >= partners_.size()) {
                return std::format("motif {}: partner {} out of range", a, b);
            }
            if (b == a) {
                return std::format("motif {} is linked to itself", a);
            }
            if (partners_[b][0] != a && partners_[b][1] != a) {
                return std::format("motif {} lists {} as a partner, but not the other way round", a, b);
            }
            ++half_edges;
        }
    }
    if (half_edges != 2 * edges_) {
        return std::format("{} partner entries for {} edges", half_edges, edges_);
    }
    return {};
}

StickerState make_sticker_state(std::size_t motifs) {
    return {StickerGraph(motifs), std::vector<std::uint8_t>(motifs, 0)};
}

}  // namespace mnemo::stickers

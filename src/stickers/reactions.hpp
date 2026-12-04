#pragma once

#include <cstdint>
#include <string_view>

#include "forces/params.hpp"
#include "stickers/graph.hpp"
#include "stickers/terms.hpp"

namespace mnemo::stickers {

struct ReactionCounts {
    std::uint64_t links = 0;
    std::uint64_t unlinks = 0;
    std::uint64_t to_o = 0;
    std::uint64_t to_d = 0;
    std::uint64_t refused = 0;  // events whose clock rang but that Metropolis or a full partner slot refused
};

enum class ReactionKind : std::uint8_t { kLink = 0, kUnlink = 1, kToO = 2, kToD = 3 };

[[nodiscard]] constexpr std::string_view reaction_kind_name(ReactionKind kind) noexcept {
    switch (kind) {
    case ReactionKind::kLink:
        return "link";
    case ReactionKind::kUnlink:
        return "unlink";
    case ReactionKind::kToO:
        return "to_o";
    case ReactionKind::kToD:
        return "to_d";
    }
    return "unknown";
}

// One accepted reaction. `step` counts the steps done when it happened: the state after that many steps,
// and every later frame, include it.
struct ReactionEvent {
    std::uint64_t step = 0;
    std::uint32_t a = 0;
    std::uint32_t b = kNoMotif;  // the partner of a link or unlink; kNoMotif for a switch
    ReactionKind kind = ReactionKind::kLink;

    friend bool operator==(const ReactionEvent&, const ReactionEvent&) = default;
};

// Change of H, at fixed positions, when edge (a, b) is made or broken. Only the edge itself and the
// triplets centred on a and on b change. Throws std::logic_error when a new edge is not allowed (a full
// partner slot). The sticker state is left as it was.
[[nodiscard]] double edge_toggle_delta(const TermContext& context, StickerState& stickers, std::uint32_t a,
                                       std::uint32_t b);

// Change of H, at fixed positions, when motif a switches D <-> O: dg0, its bending kappa(z_a) times its
// shape factor, its edges, and the triplets centred on a and on each of its partners. The sticker state
// is left as it was.
[[nodiscard]] double switch_delta(const TermContext& context, StickerState& stickers,
                                  const forces::BendParams& bend, std::uint32_t a);

}  // namespace mnemo::stickers

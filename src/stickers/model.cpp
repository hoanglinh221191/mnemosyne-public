#include "stickers/model.hpp"

#include <stdexcept>

namespace mnemo::stickers {
namespace {

// Skin of the sticker pair list: rebuilt once a sticker has moved half of it. Without a skin the list was
// rebuilt every step, which cost about 0.8 us per sticker and step in a dilute system.
constexpr double kCandidateSkin = 0.5;

const StickerParams& validated(const StickerParams& params) {
    validate(params);
    return params;
}

}  // namespace

StickerModel::StickerModel(const model::Topology& topology, const StickerParams& params,
                           const forces::BendParams& bend)
    : topology_(topology), params_(validated(params)), bend_(bend), candidates_(params_.link_r0, kCandidateSkin) {}

void StickerModel::forbid_links(const StickerGraph& graph) {
    if (graph.motif_count() != topology_.motif_count()) {
        throw std::invalid_argument("the graph of the forbidden links has another number of motifs");
    }
    forbidden_ = graph;
}

void StickerModel::only_links(const StickerGraph& graph) {
    if (graph.motif_count() != topology_.motif_count()) {
        throw std::invalid_argument("the graph of the allowed links has another number of motifs");
    }
    allowed_ = graph;
}

StickerEnergy StickerModel::energy(const core::State& state, const StickerState& stickers) const {
    const TermContext context{topology_, params_, state};
    return sticker_terms(context, stickers, nullptr);
}

StickerEnergy StickerModel::add_forces(core::State& state, const StickerState& stickers) const {
    const TermContext context{topology_, params_, state};
    return sticker_terms(context, stickers, &state);
}

stress::Tensor StickerModel::virial(const core::State& state, const StickerState& stickers) const {
    const TermContext context{topology_, params_, state};
    stress::Tensor virial;
    (void)sticker_terms(context, stickers, nullptr, &virial);
    return virial;
}

}  // namespace mnemo::stickers

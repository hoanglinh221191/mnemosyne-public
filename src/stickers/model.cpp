#include "stickers/model.hpp"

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

#include "stickers/reactions.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <stdexcept>
#include <tuple>

#include "rng/philox.hpp"
#include "stickers/model.hpp"

namespace mnemo::stickers {
namespace {

constexpr std::uint32_t kReactionStream = 0x52454131U;  // "REA1"
constexpr std::uint32_t kOrderStream = 0x4F524431U;     // "ORD1"

// The terms an edge toggle of (a, b) changes: the edge, and the triplets centred on a and on b.
double edge_local_energy(const TermContext& context, const StickerState& stickers, std::uint32_t a,
                         std::uint32_t b) {
    double energy = triplet_at(context, stickers, a, nullptr) + triplet_at(context, stickers, b, nullptr);
    if (stickers.graph.has_edge(a, b)) {
        energy += edge_terms(context, a, b, stickers.z[a], stickers.z[b], nullptr).total();
    }
    return energy;
}

// The terms a switch of motif a changes; shape is its bending shape factor.
double switch_local_energy(const TermContext& context, const StickerState& stickers,
                           const forces::BendParams& bend, double shape, std::uint32_t a) {
    const bool ordered = stickers.z[a] != 0;
    double energy = (ordered ? context.params.dg0 : 0.0) + (ordered ? bend.kappa_o : bend.kappa_d) * shape;
    energy += triplet_at(context, stickers, a, nullptr);
    for (const std::uint32_t partner : stickers.graph.partners(a)) {
        if (partner == kNoMotif) {
            continue;
        }
        energy += edge_terms(context, a, partner, stickers.z[a], stickers.z[partner], nullptr).total();
        energy += triplet_at(context, stickers, partner, nullptr);
    }
    return energy;
}

void toggle(StickerGraph& graph, std::uint32_t a, std::uint32_t b) {
    if (graph.has_edge(a, b)) {
        graph.unlink(a, b);
    } else {
        graph.link(a, b);
    }
}

void flip(std::vector<std::uint8_t>& z, std::uint32_t a) noexcept {
    z[a] = static_cast<std::uint8_t>(z[a] == 0 ? 1 : 0);
}

}  // namespace

double edge_toggle_delta(const TermContext& context, StickerState& stickers, std::uint32_t a, std::uint32_t b) {
    if (!stickers.graph.has_edge(a, b) && !stickers.graph.can_link(a, b)) {
        throw std::logic_error(std::format("an edge between motifs {} and {} is not allowed", a, b));
    }
    const double before = edge_local_energy(context, stickers, a, b);
    toggle(stickers.graph, a, b);
    const double after = edge_local_energy(context, stickers, a, b);
    toggle(stickers.graph, a, b);
    return after - before;
}

double switch_delta(const TermContext& context, StickerState& stickers, const forces::BendParams& bend,
                    std::uint32_t a) {
    const double shape = motif_bend_shape(context.topology, context.state, bend.delta, a);
    const double before = switch_local_energy(context, stickers, bend, shape, a);
    flip(stickers.z, a);
    const double after = switch_local_energy(context, stickers, bend, shape, a);
    flip(stickers.z, a);
    return after - before;
}

double StickerModel::react(const core::State& state, StickerState& stickers, double dt, double kt,
                           std::uint64_t seed, std::uint64_t step, ReactionCounts& counts,
                           std::vector<ReactionEvent>* log) {
    const auto motifs = static_cast<std::uint32_t>(topology_.motif_count());
    sticker_positions_.box = state.box;
    if (sticker_positions_.size() != motifs) {
        sticker_positions_.resize(motifs);
    }
    for (std::uint32_t m = 0; m < motifs; ++m) {
        const std::size_t bead = topology_.motif_sticker[m];
        sticker_positions_.x[m] = state.x[bead];
        sticker_positions_.y[m] = state.y[bead];
        sticker_positions_.z[m] = state.z[bead];
    }

    const double bond_probability = -std::expm1(-params_.bond_rate * dt);
    const double switch_probability = -std::expm1(-params_.switch_rate * dt);
    const rng::PhiloxKey ring_key = rng::philox_key(seed, kReactionStream);
    const rng::PhiloxKey order_key = rng::philox_key(seed, kOrderStream);
    events_.clear();
    const auto consider = [&](std::uint32_t a, std::uint32_t b, double probability) {
        const rng::PhiloxCounter counter = rng::philox_counter(step, a, b);
        const rng::PhiloxCounter block = rng::philox4x32_10(counter, ring_key);
        if (rng::open_unit(block[0], block[1]) <= probability) {
            events_.push_back({rng::philox4x32_10(counter, order_key)[0], a, b, rng::open_unit(block[2], block[3])});
        }
    };
    if (bond_probability > 0.0) {
        // A linked pair is always within R_link (its tether diverges there), so it is always a candidate.
        // The list holds the pairs within R_link + skin; the test below keeps those within R_link, the
        // same pairs (to the last bit of the distance) that a list without skin rebuilt every step gave.
        // Events are applied in the Philox order sorted below, so the list's own order does not matter.
        if (candidates_.needs_rebuild(sticker_positions_)) {
            candidates_.build(sticker_positions_);
        }
        const std::vector<std::uint32_t>& offsets = candidates_.offsets();
        const std::vector<std::uint32_t>& neighbors = candidates_.neighbors();
        const core::Box& box = sticker_positions_.box;
        const double reach2 = params_.link_r0 * params_.link_r0;
        for (std::uint32_t a = 0; a < motifs; ++a) {
            for (std::uint32_t k = offsets[a]; k < offsets[a + 1]; ++k) {
                const std::uint32_t b = neighbors[k];
                if (b <= a) {
                    continue;
                }
                const double dx = core::minimum_image(sticker_positions_.x[a] - sticker_positions_.x[b], box.lx,
                                                      box.inv_lx);
                const double dy = core::minimum_image(sticker_positions_.y[a] - sticker_positions_.y[b], box.ly,
                                                      box.inv_ly);
                const double dz = core::minimum_image(sticker_positions_.z[a] - sticker_positions_.z[b], box.lz,
                                                      box.inv_lz);
                if (dx * dx + dy * dy + dz * dz < reach2) {
                    consider(a, b, bond_probability);
                }
            }
        }
    }
    if (switch_probability > 0.0) {
        for (std::uint32_t a = 0; a < motifs; ++a) {
            consider(a, kNoMotif, switch_probability);
        }
    }
    std::sort(events_.begin(), events_.end(), [](const Event& left, const Event& right) {
        return std::tie(left.order, left.a, left.b) < std::tie(right.order, right.a, right.b);
    });

    const TermContext context{topology_, params_, state};
    double accepted_delta = 0.0;
    for (const Event& event : events_) {
        const bool is_switch = event.b == kNoMotif;
        if (!is_switch && !stickers.graph.has_edge(event.a, event.b) &&
            (!params_.new_links || !stickers.graph.can_link(event.a, event.b) ||
             barred(event.a, event.b))) {
            ++counts.refused;  // no new edges in this run, a partner slot is full, or a forbidden pair
            continue;
        }
        const double delta = is_switch ? switch_delta(context, stickers, bend_, event.a)
                                       : edge_toggle_delta(context, stickers, event.a, event.b);
        if (!(delta <= 0.0 || event.accept < std::exp(-delta / kt))) {
            ++counts.refused;
            continue;
        }
        ReactionKind kind = ReactionKind::kLink;
        if (is_switch) {
            flip(stickers.z, event.a);
            const bool ordered = stickers.z[event.a] != 0;
            ++(ordered ? counts.to_o : counts.to_d);
            kind = ordered ? ReactionKind::kToO : ReactionKind::kToD;
        } else if (stickers.graph.has_edge(event.a, event.b)) {
            stickers.graph.unlink(event.a, event.b);
            ++counts.unlinks;
            kind = ReactionKind::kUnlink;
        } else {
            stickers.graph.link(event.a, event.b);
            ++counts.links;
        }
        if (log != nullptr) {
            log->push_back({step + 1, event.a, event.b, kind});
        }
        accepted_delta += delta;
    }
    return accepted_delta;
}

}  // namespace mnemo::stickers

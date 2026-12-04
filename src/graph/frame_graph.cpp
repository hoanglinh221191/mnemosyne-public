#include "graph/frame_graph.hpp"

#include <algorithm>
#include <format>
#include <limits>
#include <stdexcept>

namespace mnemo::graph {
namespace {

constexpr std::uint32_t kNone = std::numeric_limits<std::uint32_t>::max();

std::int64_t distance(std::int64_t x, std::int64_t y) noexcept { return x < y ? y - x : x - y; }

}  // namespace

FrameGraph::FrameGraph(const StickerChains& chains, const io::GraphSnapshot& snapshot) : chains_(&chains) {
    const std::size_t motifs = chains.motifs();
    if (snapshot.z.size() != motifs) {
        throw std::invalid_argument(
            std::format("frame graph: {} motif labels for {} motifs", snapshot.z.size(), motifs));
    }
    edges_ = snapshot.edges;
    z_ = snapshot.z;
    degree_.assign(motifs, 0);
    partners_.assign(motifs, {kNone, kNone});
    std::vector<std::uint32_t> intra_count(chains.chains() + 1, 0);
    for (const Edge& edge : edges_) {
        const std::uint32_t a = edge[0];
        const std::uint32_t b = edge[1];
        if (a >= motifs || b >= motifs || a == b) {
            throw std::invalid_argument(std::format("frame graph: edge {}-{} on {} motifs", a, b, motifs));
        }
        for (const std::uint32_t m : {a, b}) {
            if (degree_[m] >= 2) {
                throw std::invalid_argument(std::format("frame graph: motif {} has a third edge", m));
            }
            partners_[m][degree_[m]] = m == a ? b : a;
            ++degree_[m];
        }
        const std::uint32_t ca = chains.chain[a];
        const std::uint32_t cb = chains.chain[b];
        if (ca == cb) {
            ++intra_count[ca];
            intra_.push_back({std::min(a, b), std::max(a, b)});
        } else {
            anchors_.push_back(ca < cb ? Anchor{a, b} : Anchor{b, a});
        }
    }
    // Intra-chain edges grouped by chain.
    std::sort(intra_.begin(), intra_.end(), [&](const Edge& x, const Edge& y) {
        return chains.chain[x[0]] != chains.chain[y[0]] ? chains.chain[x[0]] < chains.chain[y[0]] : x < y;
    });
    intra_first_.assign(chains.chains() + 1, 0);
    for (std::size_t c = 0; c < chains.chains(); ++c) {
        intra_first_[c + 1] = intra_first_[c] + intra_count[c];
    }
    // Anchors grouped by chain pair.
    std::sort(anchors_.begin(), anchors_.end(), [&](const Anchor& x, const Anchor& y) {
        const std::uint32_t xl = chains.chain[x.u];
        const std::uint32_t yl = chains.chain[y.u];
        const std::uint32_t xu = chains.chain[x.v];
        const std::uint32_t yu = chains.chain[y.v];
        if (xl != yl) {
            return xl < yl;
        }
        if (xu != yu) {
            return xu < yu;
        }
        return x.u != y.u ? x.u < y.u : x.v < y.v;
    });
    for (std::size_t k = 0; k < anchors_.size(); ++k) {
        const std::uint32_t lower = chains.chain[anchors_[k].u];
        const std::uint32_t upper = chains.chain[anchors_[k].v];
        if (pairs_.empty() || pairs_.back().lower != lower || pairs_.back().upper != upper) {
            pairs_.push_back({lower, upper, static_cast<std::uint32_t>(k), 0});
        }
        ++pairs_.back().count;
    }
}

bool FrameGraph::linked(std::uint32_t a, std::uint32_t b) const noexcept {
    return partners_[a][0] == b || partners_[a][1] == b;
}

std::int64_t backbone_path(const StickerChains& chains, std::uint32_t a, std::uint32_t b,
                           std::span<const Anchor> anchors) noexcept {
    std::int64_t best = std::numeric_limits<std::int64_t>::max();
    for (const Anchor& anchor : anchors) {
        best = std::min(best, distance(chains.bead[a], chains.bead[anchor.u]) +
                                  distance(chains.bead[b], chains.bead[anchor.v]));
    }
    return best;
}

}  // namespace mnemo::graph

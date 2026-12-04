#include "graph/shortest_path.hpp"

#include <algorithm>
#include <format>
#include <functional>
#include <limits>
#include <queue>
#include <stdexcept>
#include <tuple>

namespace mnemo::graph {

void TwoChainPath::build(const FrameGraph& frame, const ChainPair& pair, double w) {
    const StickerChains& chains = frame.chains();
    if (pair.count == 0) {
        throw std::domain_error(std::format("two-chain path: chains {} and {} share no edge", pair.lower, pair.upper));
    }
    lower_first_ = chains.first_motif[pair.lower];
    lower_count_ = chains.motifs_of(pair.lower);
    upper_first_ = chains.first_motif[pair.upper];
    upper_count_ = chains.motifs_of(pair.upper);
    const std::uint32_t n = lower_count_ + upper_count_;
    const auto node = [&](std::uint32_t motif) {
        return motif >= lower_first_ && motif < lower_first_ + lower_count_ ? motif - lower_first_
                                                                           : lower_count_ + (motif - upper_first_);
    };
    adjacency_.resize(n);
    for (std::uint32_t k = 0; k < n; ++k) {
        adjacency_[k].clear();
    }
    const auto join = [&](std::uint32_t x, std::uint32_t y, double length) {
        adjacency_[x].emplace_back(y, length);
        adjacency_[y].emplace_back(x, length);
    };
    // Backbones: consecutive stickers, as many bonds as beads between them.
    for (const auto [first, count, offset] : {std::tuple{lower_first_, lower_count_, 0U},
                                              std::tuple{upper_first_, upper_count_, lower_count_}}) {
        for (std::uint32_t k = 0; k + 1 < count; ++k) {
            join(offset + k, offset + k + 1,
                 static_cast<double>(chains.bead[first + k + 1] - chains.bead[first + k]));
        }
    }
    const double edge = 1.0 / w;
    for (const Anchor& anchor : frame.anchors(pair)) {
        join(node(anchor.u), node(anchor.v), edge);
    }
    for (const std::uint32_t c : {pair.lower, pair.upper}) {
        for (const Edge& e : frame.intra_edges(c)) {
            join(node(e[0]), node(e[1]), edge);
        }
    }
    // Dense Dijkstra from each motif of the lower chain.
    constexpr double kInf = std::numeric_limits<double>::infinity();
    table_.assign(static_cast<std::size_t>(lower_count_) * upper_count_, kInf);
    dist_.resize(n);
    done_.resize(n);
    for (std::uint32_t s = 0; s < lower_count_; ++s) {
        std::fill(dist_.begin(), dist_.end(), kInf);
        std::fill(done_.begin(), done_.end(), std::uint8_t{0});
        dist_[s] = 0.0;
        for (std::uint32_t round = 0; round < n; ++round) {
            std::uint32_t best = n;
            double best_d = kInf;
            for (std::uint32_t k = 0; k < n; ++k) {
                if (done_[k] == 0 && dist_[k] < best_d) {
                    best_d = dist_[k];
                    best = k;
                }
            }
            if (best == n) {
                break;
            }
            done_[best] = 1;
            for (const auto& [next, length] : adjacency_[best]) {
                if (best_d + length < dist_[next]) {
                    dist_[next] = best_d + length;
                }
            }
        }
        for (std::uint32_t k = 0; k < upper_count_; ++k) {
            table_[static_cast<std::size_t>(s) * upper_count_ + k] = dist_[lower_count_ + k];
        }
    }
}

BeadTwoChainPath::BeadTwoChainPath(const model::Topology& topology, const FrameGraph& frame, const ChainPair& pair,
                                   double w)
    : topology_(&topology) {
    lower_begin_ = topology.chain_begin[pair.lower];
    lower_beads_ = topology.chain_begin[pair.lower + 1] - lower_begin_;
    upper_begin_ = topology.chain_begin[pair.upper];
    const std::size_t upper_beads = topology.chain_begin[pair.upper + 1] - upper_begin_;
    const std::size_t total = lower_beads_ + upper_beads;
    adjacency_.assign(total, {});
    const auto join = [&](std::size_t x, std::size_t y, double length) {
        adjacency_[x].emplace_back(y, length);
        adjacency_[y].emplace_back(x, length);
    };
    for (std::size_t k = 0; k + 1 < lower_beads_; ++k) {
        join(k, k + 1, 1.0);
    }
    for (std::size_t k = 0; k + 1 < upper_beads; ++k) {
        join(lower_beads_ + k, lower_beads_ + k + 1, 1.0);
    }
    const auto sticker_node = [&](std::uint32_t motif) { return node_of_bead(topology.motif_sticker[motif]); };
    for (const Anchor& anchor : frame.anchors(pair)) {
        join(sticker_node(anchor.u), sticker_node(anchor.v), 1.0 / w);
    }
    for (const std::uint32_t c : {pair.lower, pair.upper}) {
        for (const Edge& e : frame.intra_edges(c)) {
            join(sticker_node(e[0]), sticker_node(e[1]), 1.0 / w);
        }
    }
}

std::size_t BeadTwoChainPath::node_of_bead(std::size_t bead) const noexcept {
    return bead < lower_begin_ + lower_beads_ && bead >= lower_begin_ ? bead - lower_begin_
                                                                      : lower_beads_ + (bead - upper_begin_);
}

double BeadTwoChainPath::distance(std::uint32_t a, std::uint32_t b) {
    const std::size_t s = node_of_bead(topology_->motif_sticker[a]);
    if (s != source_) {
        constexpr double kInf = std::numeric_limits<double>::infinity();
        dist_.assign(adjacency_.size(), kInf);
        using Item = std::pair<double, std::size_t>;
        std::priority_queue<Item, std::vector<Item>, std::greater<>> heap;
        dist_[s] = 0.0;
        heap.emplace(0.0, s);
        while (!heap.empty()) {
            const auto [d, x] = heap.top();
            heap.pop();
            if (d > dist_[x]) {
                continue;
            }
            for (const auto& [y, length] : adjacency_[x]) {
                if (d + length < dist_[y]) {
                    dist_[y] = d + length;
                    heap.emplace(dist_[y], y);
                }
            }
        }
        source_ = s;
    }
    return dist_[node_of_bead(topology_->motif_sticker[b])];
}

}  // namespace mnemo::graph

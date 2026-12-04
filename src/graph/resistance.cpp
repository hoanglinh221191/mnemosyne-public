#include "graph/resistance.hpp"

#include <algorithm>
#include <format>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace mnemo::graph {
namespace {

// Union-find over chains, with path halving; the root of a set is its lowest chain.
std::uint32_t find_root(std::vector<std::uint32_t>& parent, std::uint32_t x) noexcept {
    while (parent[x] != x) {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    return x;
}

void join(std::vector<std::uint32_t>& parent, std::uint32_t x, std::uint32_t y) noexcept {
    x = find_root(parent, x);
    y = find_root(parent, y);
    if (x != y) {
        parent[std::max(x, y)] = std::min(x, y);
    }
}

}  // namespace

void append_reduced_edges(const StickerChains& chains, std::span<const std::uint32_t> chain_list,
                          std::span<const Edge> edges, double w, std::span<const std::uint32_t> local,
                          std::vector<linalg::WeightedEdge>& out) {
    for (const std::uint32_t c : chain_list) {
        for (std::uint32_t m = chains.first_motif[c]; m + 1 < chains.first_motif[c + 1]; ++m) {
            out.push_back({local[m], local[m + 1], 1.0 / static_cast<double>(chains.bead[m + 1] - chains.bead[m])});
        }
    }
    for (const Edge& edge : edges) {
        out.push_back({local[edge[0]], local[edge[1]], w});
    }
}

NetworkResistance::NetworkResistance(const FrameGraph& frame, double w, std::span<const std::uint8_t> query,
                                     const linalg::SpdKernels& kernels, std::vector<double>& scratch) {
    const StickerChains& chains = frame.chains();
    const std::size_t chain_count = chains.chains();
    const std::size_t motifs = chains.motifs();
    if (query.size() != motifs) {
        throw std::invalid_argument(std::format("network resistance: {} query flags for {} motifs", query.size(), motifs));
    }
    std::vector<std::uint32_t> parent(chain_count);
    std::iota(parent.begin(), parent.end(), 0U);
    for (const ChainPair& pair : frame.pairs()) {
        join(parent, pair.lower, pair.upper);
    }
    // Chains of each component, in increasing order; components ordered by their lowest chain.
    std::vector<std::uint32_t> root(chain_count);
    std::vector<std::uint32_t> queried(chain_count, 0);
    for (std::uint32_t c = 0; c < chain_count; ++c) {
        root[c] = find_root(parent, c);
        for (std::uint32_t m = chains.first_motif[c]; m < chains.first_motif[c + 1]; ++m) {
            queried[root[c]] += query[m] != 0 ? 1U : 0U;
        }
    }
    block_of_.assign(motifs, -1);
    local_.assign(motifs, 0);
    std::vector<std::int32_t> block_of_root(chain_count, -1);
    std::vector<std::vector<std::uint32_t>> component_chains;
    for (std::uint32_t c = 0; c < chain_count; ++c) {
        if (queried[root[c]] < 2) {
            continue;
        }
        if (block_of_root[root[c]] < 0) {
            block_of_root[root[c]] = static_cast<std::int32_t>(component_chains.size());
            component_chains.emplace_back();
        }
        component_chains[static_cast<std::size_t>(block_of_root[root[c]])].push_back(c);
    }
    blocks_.resize(component_chains.size());
    std::vector<linalg::WeightedEdge> edges;
    std::vector<Edge> component_edges;
    for (std::size_t k = 0; k < component_chains.size(); ++k) {
        const std::vector<std::uint32_t>& list = component_chains[k];
        // Nodes: motifs not queried first, then the queried ones, each in increasing order.
        std::uint32_t next = 0;
        std::uint32_t f = 0;
        for (const int pass : {0, 1}) {
            for (const std::uint32_t c : list) {
                for (std::uint32_t m = chains.first_motif[c]; m < chains.first_motif[c + 1]; ++m) {
                    if ((query[m] != 0) == (pass == 1)) {
                        local_[m] = next++;
                        block_of_[m] = static_cast<std::int32_t>(k);
                        f += pass == 1 ? 1U : 0U;
                    }
                }
            }
        }
        component_edges.clear();
        for (const Edge& edge : frame.edges()) {
            if (block_of_[edge[0]] == static_cast<std::int32_t>(k)) {
                component_edges.push_back(edge);
            }
        }
        edges.clear();
        append_reduced_edges(chains, list, component_edges, w, local_, edges);
        blocks_[k].build(next, edges, f, kernels, scratch);
        largest_ = std::max<std::size_t>(largest_, next);
    }
}

double NetworkResistance::resistance(std::uint32_t a, std::uint32_t b) const noexcept {
    if (block_of_[a] < 0 || block_of_[a] != block_of_[b]) {
        return std::numeric_limits<double>::infinity();
    }
    return blocks_[static_cast<std::size_t>(block_of_[a])].resistance(local_[a], local_[b]);
}

void TwoChainResistance::build(const FrameGraph& frame, const ChainPair& pair, double w,
                               const linalg::SpdKernels& kernels, std::vector<double>& scratch) {
    const StickerChains& chains = frame.chains();
    if (pair.count == 0) {
        throw std::domain_error(std::format("two-chain resistance: chains {} and {} share no edge", pair.lower, pair.upper));
    }
    lower_first_ = chains.first_motif[pair.lower];
    lower_count_ = chains.motifs_of(pair.lower);
    upper_first_ = chains.first_motif[pair.upper];
    const std::uint32_t upper_count = chains.motifs_of(pair.upper);
    const std::uint32_t m = lower_count_ + upper_count;
    // Local nodes: the motifs of the lower chain, then those of the upper chain.
    std::vector<std::uint32_t> local(chains.motifs(), 0);
    for (std::uint32_t k = 0; k < lower_count_; ++k) {
        local[lower_first_ + k] = k;
    }
    for (std::uint32_t k = 0; k < upper_count; ++k) {
        local[upper_first_ + k] = lower_count_ + k;
    }
    std::vector<Edge> pair_edges;
    for (const Anchor& anchor : frame.anchors(pair)) {
        pair_edges.push_back({anchor.u, anchor.v});
    }
    for (const std::uint32_t c : {pair.lower, pair.upper}) {
        for (const Edge& edge : frame.intra_edges(c)) {
            pair_edges.push_back(edge);
        }
    }
    edges_.clear();
    const std::uint32_t list[2] = {pair.lower, pair.upper};
    append_reduced_edges(chains, list, pair_edges, w, local, edges_);
    block_.build(m, edges_, m, kernels, scratch);
}

double TwoChainResistance::resistance(std::uint32_t a, std::uint32_t b) const noexcept {
    const auto node = [&](std::uint32_t motif) {
        return motif >= lower_first_ && motif < lower_first_ + lower_count_ ? motif - lower_first_
                                                                           : lower_count_ + (motif - upper_first_);
    };
    return block_.resistance(node(a), node(b));
}

}  // namespace mnemo::graph

#include "graph/bead_reference.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <stdexcept>
#include <utility>

namespace mnemo::graph {

std::vector<double> gauss_jordan_inverse(std::vector<double> matrix, std::size_t n, double tiny) {
    std::vector<double> inverse(n * n, 0.0);
    for (std::size_t k = 0; k < n; ++k) {
        inverse[k * n + k] = 1.0;
    }
    for (std::size_t column = 0; column < n; ++column) {
        std::size_t pivot = column;
        double largest = 0.0;
        for (std::size_t row = column; row < n; ++row) {
            const double value = std::abs(matrix[row * n + column]);
            if (value > largest) {
                largest = value;
                pivot = row;
            }
        }
        double scale = 0.0;
        for (std::size_t row = 0; row < n; ++row) {
            scale = std::max(scale, std::abs(matrix[row * n + column]));
        }
        if (!(largest > tiny * scale)) {
            throw std::domain_error(std::format("Gauss-Jordan: pivot {} of column {} vanishes", largest, column));
        }
        if (pivot != column) {
            for (std::size_t k = 0; k < n; ++k) {
                std::swap(matrix[pivot * n + k], matrix[column * n + k]);
                std::swap(inverse[pivot * n + k], inverse[column * n + k]);
            }
        }
        const double inv = 1.0 / matrix[column * n + column];
        for (std::size_t k = 0; k < n; ++k) {
            matrix[column * n + k] *= inv;
            inverse[column * n + k] *= inv;
        }
        for (std::size_t row = 0; row < n; ++row) {
            const double factor = matrix[row * n + column];
            if (row == column || factor == 0.0) {
                continue;
            }
            for (std::size_t k = 0; k < n; ++k) {
                matrix[row * n + k] -= factor * matrix[column * n + k];
                inverse[row * n + k] -= factor * inverse[column * n + k];
            }
        }
    }
    return inverse;
}

BeadTwoChainReference::BeadTwoChainReference(const model::Topology& topology, const FrameGraph& frame,
                                             const ChainPair& pair, double w)
    : topology_(&topology) {
    lower_begin_ = topology.chain_begin[pair.lower];
    lower_beads_ = topology.chain_begin[pair.lower + 1] - lower_begin_;
    upper_begin_ = topology.chain_begin[pair.upper];
    const std::size_t upper_beads = topology.chain_begin[pair.upper + 1] - upper_begin_;
    const std::size_t total = lower_beads_ + upper_beads;
    const std::size_t grounded = total - 1;  // the last bead of the upper chain
    n_ = total - 1;
    std::vector<double> laplacian(n_ * n_, 0.0);
    const auto add = [&](std::size_t x, std::size_t y, double c) {
        if (x != grounded) {
            laplacian[x * n_ + x] += c;
        }
        if (y != grounded) {
            laplacian[y * n_ + y] += c;
        }
        if (x != grounded && y != grounded) {
            laplacian[x * n_ + y] -= c;
            laplacian[y * n_ + x] -= c;
        }
    };
    for (std::size_t k = 0; k + 1 < lower_beads_; ++k) {
        add(k, k + 1, 1.0);
    }
    for (std::size_t k = 0; k + 1 < upper_beads; ++k) {
        add(lower_beads_ + k, lower_beads_ + k + 1, 1.0);
    }
    const auto sticker_node = [&](std::uint32_t motif) { return node_of_bead(topology.motif_sticker[motif]); };
    for (const Anchor& anchor : frame.anchors(pair)) {
        add(sticker_node(anchor.u), sticker_node(anchor.v), w);
    }
    for (const std::uint32_t c : {pair.lower, pair.upper}) {
        for (const Edge& edge : frame.intra_edges(c)) {
            add(sticker_node(edge[0]), sticker_node(edge[1]), w);
        }
    }
    inverse_ = gauss_jordan_inverse(std::move(laplacian), n_, 1e-13);
}

std::size_t BeadTwoChainReference::node_of_bead(std::size_t bead) const noexcept {
    return bead < lower_begin_ + lower_beads_ && bead >= lower_begin_ ? bead - lower_begin_
                                                                      : lower_beads_ + (bead - upper_begin_);
}

double BeadTwoChainReference::entry(std::size_t x, std::size_t y) const noexcept {
    return x >= n_ || y >= n_ ? 0.0 : inverse_[x * n_ + y];
}

double BeadTwoChainReference::resistance(std::uint32_t a, std::uint32_t b) const noexcept {
    const std::size_t x = node_of_bead(topology_->motif_sticker[a]);
    const std::size_t y = node_of_bead(topology_->motif_sticker[b]);
    return entry(x, x) + entry(y, y) - 2.0 * entry(x, y);
}

}  // namespace mnemo::graph

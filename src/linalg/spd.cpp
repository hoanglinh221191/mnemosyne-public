#include "linalg/spd.hpp"

#include <cmath>
#include <format>
#include <stdexcept>

#include "linalg/spd_kernel.hpp"

namespace mnemo::linalg {

SpdKernels spd_kernels(simd::Isa isa) noexcept {
    if (isa == simd::Isa::kAvx2 || isa == simd::Isa::kAvx512) {
        return {kernels::laplacian_factor_avx2, kernels::tail_inverse_avx2, kernels::distance2_avx2,
                kernels::norm2_avx2, simd::Isa::kAvx2};
    }
    return {kernels::laplacian_factor_scalar, kernels::tail_inverse_scalar, kernels::distance2_scalar,
            kernels::norm2_scalar, simd::Isa::kScalar};
}

std::size_t padded_stride(std::size_t n) noexcept {
    std::size_t stride = (n + 3) / 4 * 4;
    if (stride % 64 == 0) {
        stride += 4;
    }
    return stride == 0 ? 4 : stride;
}

void LaplacianTail::build(std::size_t m, std::span<const WeightedEdge> edges, std::size_t f, const SpdKernels& kernels,
                          std::vector<double>& scratch) {
    if (m < 2 || f > m || f == 0) {
        throw std::invalid_argument(std::format("LaplacianTail: {} queried nodes of {}", f, m));
    }
    m_ = m;
    f_ = f;
    kernels_ = kernels;
    const std::size_t n = m - 1;  // node x >= 1 is row x - 1 of A; row n is the grounded node 0
    const std::size_t ld = padded_stride(n);
    scratch.assign((n + 1) * ld, 0.0);
    for (const WeightedEdge& edge : edges) {
        if (edge.a >= m || edge.b >= m || edge.a == edge.b || !(edge.conductance > 0.0) ||
            !std::isfinite(edge.conductance)) {
            throw std::invalid_argument(
                std::format("LaplacianTail: edge {}-{} of conductance {} on {} nodes", edge.a, edge.b, edge.conductance, m));
        }
        const std::size_t lo = edge.a < edge.b ? edge.a : edge.b;
        const std::size_t hi = edge.a < edge.b ? edge.b : edge.a;
        scratch[(hi - 1) * ld + (hi - 1)] += edge.conductance;
        if (lo > 0) {
            scratch[(lo - 1) * ld + (lo - 1)] += edge.conductance;
            scratch[(hi - 1) * ld + (lo - 1)] -= edge.conductance;  // the lower triangle is the one read
        } else {
            scratch[n * ld + (hi - 1)] -= edge.conductance;  // the ground row
        }
    }
    const std::size_t failed = kernels.factor(scratch.data(), n, ld, kPivotRatio);
    if (failed != n) {
        throw std::domain_error(std::format(
            "the grounded Laplacian of {} nodes is not positive definite at node {}: the graph is not connected", m,
            failed + 1));
    }
    // Rows of U: the queried nodes, without the grounded node 0 when it is one of them.
    first_node_ = m - f == 0 ? 1 : m - f;
    rows_ = m - first_node_;
    ldu_ = padded_stride(rows_);
    u_.assign(rows_ * ldu_, 0.0);
    kernels.tail_inverse(scratch.data(), n, ld, first_node_ - 1, u_.data(), ldu_);
}

double LaplacianTail::resistance(std::size_t x, std::size_t y) const noexcept {
    if (x == y) {
        return 0.0;
    }
    if (x > y) {
        const std::size_t t = x;
        x = y;
        y = t;
    }
    const std::size_t ry = y - first_node_;
    const double* uy = u_.data() + ry * ldu_;
    if (x < first_node_) {  // the grounded node: u_x = 0
        return kernels_.norm2(uy + ry, rows_ - ry);
    }
    const std::size_t rx = x - first_node_;
    const double* ux = u_.data() + rx * ldu_;
    // u_x is zero before column rx and u_y before column ry > rx.
    return kernels_.norm2(ux + rx, ry - rx) + kernels_.distance2(ux + ry, uy + ry, rows_ - ry);
}

}  // namespace mnemo::linalg

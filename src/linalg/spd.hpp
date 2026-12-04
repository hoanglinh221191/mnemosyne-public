#pragma once

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "simd/isa.hpp"

namespace mnemo::linalg {

// The dense SPD kernels of one instruction set (spd_kernel.hpp).
struct SpdKernels {
    std::size_t (*factor)(double* a, std::size_t n, std::size_t ld, double pivot_ratio) noexcept;  // GTH Cholesky
    void (*tail_inverse)(const double* l, std::size_t n, std::size_t ld, std::size_t first, double* u,
                         std::size_t ldu) noexcept;
    double (*distance2)(const double* x, const double* y, std::size_t count) noexcept;
    double (*norm2)(const double* x, std::size_t count) noexcept;
    simd::Isa isa;
};

// AVX2 and AVX-512 CPUs get the AVX2 kernels; scalar and AVX CPUs the scalar ones.
[[nodiscard]] SpdKernels spd_kernels(simd::Isa isa) noexcept;

// Row stride for an n-wide matrix: a multiple of 4 doubles that is not a multiple of 64, so that the rows a
// four-row dot product reads do not fall into the same cache sets.
[[nodiscard]] std::size_t padded_stride(std::size_t n) noexcept;

// The pivot test of the Cholesky factor: a pivot must exceed this fraction of its diagonal entry. A grounded
// Laplacian of a connected graph passes by many orders of magnitude; a graph that falls apart does not.
inline constexpr double kPivotRatio = 1e-12;

// An edge of a weighted graph on local nodes.
struct WeightedEdge {
    std::uint32_t a = 0;
    std::uint32_t b = 0;
    double conductance = 0.0;
};

// Effective resistances among the last f nodes of a connected graph on nodes 0..m-1.
//
// Node 0 is grounded: its row and column are struck out of the Laplacian, which leaves a symmetric positive
// definite matrix A (m - 1 square). A = C C^T (Cholesky), and U = (C_T)^-T for the trailing block C_T of the
// rows of the queried nodes, so that U U^T is the block of A^-1 among them. With u_x the row of U of node x
// (zero for the grounded node), R(x, y) = (e_x - e_y)^T A^-1 (e_x - e_y) = |u_x - u_y|^2: a sum of squares,
// with no cancellation between the diagonal and the off-diagonal entries of A^-1.
//
// The factor takes its pivots from the row sums of the Schur complements (Grassmann-Taksar-Heyman, see
// spd_kernel.hpp), so every entry of C and U is formed from terms of one sign and its relative error does not
// grow with the condition number of A (O'Cinneide, Numer. Math. 65, 1993, for the same algorithm on Markov
// chains). The ordinary pivot A_jj - sum C_jp^2 lost up to log10(A_jj G_jj) digits on a node far from the
// ground (G = A^-1): up to 1e-12 relative in R on the networks of the risk set. What remains is the subtraction
// u_x - u_y, which costs a factor of about sqrt(G_xx / R(x, y)).
//
// Cost: (m - 1)^3 / 6 multiply-adds for the factor, f^3 / 6 for U, and at most f per resistance.
class LaplacianTail {
public:
    // Throws std::invalid_argument for f > m, m < 2, a node out of range or a conductance that is not positive
    // and finite, and std::domain_error when a pivot fails (the graph is not connected).
    void build(std::size_t m, std::span<const WeightedEdge> edges, std::size_t f, const SpdKernels& kernels,
               std::vector<double>& scratch);

    // R between nodes x and y, both in [m - f, m); 0 when x == y.
    [[nodiscard]] double resistance(std::size_t x, std::size_t y) const noexcept;

    [[nodiscard]] std::size_t nodes() const noexcept { return m_; }
    [[nodiscard]] std::size_t queried() const noexcept { return f_; }

private:
    std::size_t m_ = 0;
    std::size_t f_ = 0;
    std::size_t first_node_ = 0;  // node of row 0 of U; the grounded node 0 has no row when it is queried
    std::size_t rows_ = 0;
    std::size_t ldu_ = 0;
    std::vector<double> u_;
    SpdKernels kernels_{};
};

}  // namespace mnemo::linalg

#pragma once

#include <cstddef>

// Plain declarations shared by the dense SPD kernels. The AVX2 file is compiled with -mavx2 -mfma, so this
// header must stay free of inline functions (see forces/wca_kernel.hpp): an inline function compiled with AVX2
// could be the copy the linker keeps for every caller.
//
// Matrices are row-major with row stride `ld` (doubles). Each kernel is sequential and its summation order is
// fixed, so a result depends on the kernel and the input only, never on the thread that calls it.
namespace mnemo::linalg::kernels {

// Cholesky factor A = L L^T of a grounded Laplacian, in place, with the pivots of Grassmann, Taksar and Heyman.
// a has n + 1 rows: rows 0..n-1 hold the lower triangle of A (n x n), row n the entries between the grounded node
// and nodes 0..n-1 (minus the conductance to ground, 0 for no edge), so that every row of the full Laplacian
// sums to zero. Column j is formed left-looking, v_k = a_kj - sum_(p<j) L_kp L_jp for the rows k > j and the
// ground row; every v_k is <= 0 and every product L_kp L_jp >= 0, so nothing cancels. The pivot is not
// A_jj - sum_p L_jp^2, which loses about log10(A_jj G_jj) digits on a node far from the ground (G = A^-1), but
// the row sum of the Schur complement, d_j = -sum_(k>j) v_k, a sum of terms of one sign: L_jj = sqrt(d_j) and
// L_kj = v_k / L_jj. Writes L in the lower triangle, its ground row in row n, and zeros the strict upper
// triangle. Returns n on success; otherwise the first column whose pivot was not above pivot_ratio * A_jj (or not
// finite: a component without the ground), with the factor left partial.
std::size_t laplacian_factor_scalar(double* a, std::size_t n, std::size_t ld, double pivot_ratio) noexcept;
std::size_t laplacian_factor_avx2(double* a, std::size_t n, std::size_t ld, double pivot_ratio) noexcept;

// U = (L_T)^-T for the trailing block L_T = L[first:n, first:n] of a Cholesky factor l (lower triangular, as
// laplacian_factor_* leaves it). U is upper triangular, f x f with f = n - first, stored row-major with stride
// ldu; its strict lower triangle is set to zero. Then U U^T is the trailing block of A^-1. For a Laplacian factor
// (off-diagonal entries <= 0) every U_ij >= 0 and every sum adds terms of one sign.
void tail_inverse_scalar(const double* l, std::size_t n, std::size_t ld, std::size_t first, double* u,
                         std::size_t ldu) noexcept;
void tail_inverse_avx2(const double* l, std::size_t n, std::size_t ld, std::size_t first, double* u,
                       std::size_t ldu) noexcept;

// sum_k (x_k - y_k)^2 over k < count.
double distance2_scalar(const double* x, const double* y, std::size_t count) noexcept;
double distance2_avx2(const double* x, const double* y, std::size_t count) noexcept;

// sum_k x_k^2 over k < count.
double norm2_scalar(const double* x, std::size_t count) noexcept;
double norm2_avx2(const double* x, std::size_t count) noexcept;

}  // namespace mnemo::linalg::kernels

// Scalar dense SPD kernels: the reference the AVX2 kernels are tested against, and the path for CPUs without
// AVX2. Row-oriented throughout: every inner loop runs along a row, so the same loops vectorise in spd_avx2.cpp.
#include <cmath>
#include <cstddef>

#include "linalg/spd_kernel.hpp"

namespace mnemo::linalg::kernels {
namespace {

double dot(const double* x, const double* y, std::size_t count) noexcept {
    double sum = 0.0;
    for (std::size_t k = 0; k < count; ++k) {
        sum += x[k] * y[k];
    }
    return sum;
}

}  // namespace

std::size_t laplacian_factor_scalar(double* a, std::size_t n, std::size_t ld, double pivot_ratio) noexcept {
    for (std::size_t j = 0; j < n; ++j) {
        double* pivot_row = a + j * ld;
        double sum = 0.0;  // the Schur off-diagonals of column j, rows j+1..n in order, all <= 0
        for (std::size_t k = j + 1; k <= n; ++k) {
            double* row = a + k * ld;
            row[j] -= dot(row, pivot_row, j);
            sum += row[j];
        }
        const double diagonal = pivot_row[j];
        const double pivot = -sum;
        if (!(pivot > pivot_ratio * diagonal) || !std::isfinite(pivot)) {
            return j;
        }
        const double l = std::sqrt(pivot);
        pivot_row[j] = l;
        for (std::size_t k = j + 1; k <= n; ++k) {
            a[k * ld + j] /= l;
        }
        for (std::size_t k = j + 1; k < n; ++k) {
            pivot_row[k] = 0.0;
        }
    }
    return n;
}

void tail_inverse_scalar(const double* l, std::size_t n, std::size_t ld, std::size_t first, double* u,
                         std::size_t ldu) noexcept {
    const std::size_t f = n - first;
    // Row i of U from the rows below it: U_ij = -U_ii sum_{k > i} L_(k,i) U_kj, U_ii = 1 / L_ii (local indices).
    for (std::size_t i = f; i-- > 0;) {
        double* row = u + i * ldu;
        for (std::size_t j = 0; j < f; ++j) {
            row[j] = 0.0;
        }
        const std::size_t column = first + i;
        for (std::size_t k = i + 1; k < f; ++k) {
            const double c = l[(first + k) * ld + column];
            if (c == 0.0) {
                continue;
            }
            const double* below = u + k * ldu;
            for (std::size_t j = k; j < f; ++j) {
                row[j] += c * below[j];
            }
        }
        const double inverse = 1.0 / l[column * ld + column];
        for (std::size_t j = i + 1; j < f; ++j) {
            row[j] = -inverse * row[j];
        }
        row[i] = inverse;
    }
}

double distance2_scalar(const double* x, const double* y, std::size_t count) noexcept {
    double sum = 0.0;
    for (std::size_t k = 0; k < count; ++k) {
        const double d = x[k] - y[k];
        sum += d * d;
    }
    return sum;
}

double norm2_scalar(const double* x, std::size_t count) noexcept { return dot(x, x, count); }

}  // namespace mnemo::linalg::kernels

// Dense SPD kernels for AVX2 + FMA, 4 doubles per lane group. Compiled with -mavx2 -mfma; see spd_kernel.hpp
// for why this file includes no header with inline code (not even <cmath>: the square root is _mm_sqrt_sd).
#include <immintrin.h>

#include <cstddef>

#include "linalg/spd_kernel.hpp"

namespace mnemo::linalg::kernels {
namespace {

inline double horizontal_sum(__m256d v) noexcept {
    const __m128d pair = _mm_add_pd(_mm256_castpd256_pd128(v), _mm256_extractf128_pd(v, 1));
    return _mm_cvtsd_f64(_mm_add_sd(pair, _mm_unpackhi_pd(pair, pair)));
}

inline double square_root(double x) noexcept { return _mm_cvtsd_f64(_mm_sqrt_sd(_mm_setzero_pd(), _mm_set_sd(x))); }

inline bool finite(double x) noexcept { return x - x == 0.0; }  // false for an infinity or a NaN

// sum_k x_k y_k over k < count: two vector accumulators, then the scalar tail.
inline double dot(const double* x, const double* y, std::size_t count) noexcept {
    __m256d acc0 = _mm256_setzero_pd();
    __m256d acc1 = _mm256_setzero_pd();
    std::size_t k = 0;
    for (; k + 8 <= count; k += 8) {
        acc0 = _mm256_fmadd_pd(_mm256_loadu_pd(x + k), _mm256_loadu_pd(y + k), acc0);
        acc1 = _mm256_fmadd_pd(_mm256_loadu_pd(x + k + 4), _mm256_loadu_pd(y + k + 4), acc1);
    }
    if (k + 4 <= count) {
        acc0 = _mm256_fmadd_pd(_mm256_loadu_pd(x + k), _mm256_loadu_pd(y + k), acc0);
        k += 4;
    }
    double sum = horizontal_sum(_mm256_add_pd(acc0, acc1));
    for (; k < count; ++k) {
        sum += x[k] * y[k];
    }
    return sum;
}

// Four dot products of x with y0..y3 over k < count: x is loaded once per step, then the scalar tail.
inline void dot4(const double* x, const double* y0, const double* y1, const double* y2, const double* y3,
                 std::size_t count, double* out) noexcept {
    __m256d acc0 = _mm256_setzero_pd();
    __m256d acc1 = _mm256_setzero_pd();
    __m256d acc2 = _mm256_setzero_pd();
    __m256d acc3 = _mm256_setzero_pd();
    std::size_t k = 0;
    for (; k + 4 <= count; k += 4) {
        const __m256d xv = _mm256_loadu_pd(x + k);
        acc0 = _mm256_fmadd_pd(xv, _mm256_loadu_pd(y0 + k), acc0);
        acc1 = _mm256_fmadd_pd(xv, _mm256_loadu_pd(y1 + k), acc1);
        acc2 = _mm256_fmadd_pd(xv, _mm256_loadu_pd(y2 + k), acc2);
        acc3 = _mm256_fmadd_pd(xv, _mm256_loadu_pd(y3 + k), acc3);
    }
    double s0 = horizontal_sum(acc0);
    double s1 = horizontal_sum(acc1);
    double s2 = horizontal_sum(acc2);
    double s3 = horizontal_sum(acc3);
    for (; k < count; ++k) {
        s0 += x[k] * y0[k];
        s1 += x[k] * y1[k];
        s2 += x[k] * y2[k];
        s3 += x[k] * y3[k];
    }
    out[0] = s0;
    out[1] = s1;
    out[2] = s2;
    out[3] = s3;
}

}  // namespace

std::size_t laplacian_factor_avx2(double* a, std::size_t n, std::size_t ld, double pivot_ratio) noexcept {
    for (std::size_t j = 0; j < n; ++j) {
        double* pivot_row = a + j * ld;
        // Rows j+1..n (n: the ground row), four at a time: their dot products with row j share its loads. The
        // off-diagonals are summed in row order afterwards, so the order does not depend on the blocking.
        std::size_t k = j + 1;
        for (; k + 3 <= n; k += 4) {
            double* r0 = a + k * ld;
            double s[4];
            dot4(pivot_row, r0, r0 + ld, r0 + 2 * ld, r0 + 3 * ld, j, s);
            r0[j] -= s[0];
            r0[ld + j] -= s[1];
            r0[2 * ld + j] -= s[2];
            r0[3 * ld + j] -= s[3];
        }
        for (; k <= n; ++k) {
            double* row = a + k * ld;
            row[j] -= dot(row, pivot_row, j);
        }
        double sum = 0.0;
        for (k = j + 1; k <= n; ++k) {
            sum += a[k * ld + j];
        }
        const double diagonal = pivot_row[j];
        const double pivot = -sum;
        if (!(pivot > pivot_ratio * diagonal) || !finite(pivot)) {
            return j;
        }
        const double l = square_root(pivot);
        pivot_row[j] = l;
        for (k = j + 1; k <= n; ++k) {
            a[k * ld + j] /= l;
        }
        for (k = j + 1; k < n; ++k) {
            pivot_row[k] = 0.0;
        }
    }
    return n;
}

void tail_inverse_avx2(const double* l, std::size_t n, std::size_t ld, std::size_t first, double* u,
                       std::size_t ldu) noexcept {
    const std::size_t f = n - first;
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
            const __m256d cv = _mm256_set1_pd(c);
            std::size_t j = k;
            for (; j + 4 <= f; j += 4) {
                _mm256_storeu_pd(row + j, _mm256_fmadd_pd(cv, _mm256_loadu_pd(below + j), _mm256_loadu_pd(row + j)));
            }
            for (; j < f; ++j) {
                row[j] += c * below[j];
            }
        }
        const double inverse = 1.0 / l[column * ld + column];
        const __m256d scale = _mm256_set1_pd(-inverse);
        std::size_t j = i + 1;
        for (; j + 4 <= f; j += 4) {
            _mm256_storeu_pd(row + j, _mm256_mul_pd(scale, _mm256_loadu_pd(row + j)));
        }
        for (; j < f; ++j) {
            row[j] = -inverse * row[j];
        }
        row[i] = inverse;
    }
}

double distance2_avx2(const double* x, const double* y, std::size_t count) noexcept {
    __m256d acc0 = _mm256_setzero_pd();
    __m256d acc1 = _mm256_setzero_pd();
    std::size_t k = 0;
    for (; k + 8 <= count; k += 8) {
        const __m256d d0 = _mm256_sub_pd(_mm256_loadu_pd(x + k), _mm256_loadu_pd(y + k));
        const __m256d d1 = _mm256_sub_pd(_mm256_loadu_pd(x + k + 4), _mm256_loadu_pd(y + k + 4));
        acc0 = _mm256_fmadd_pd(d0, d0, acc0);
        acc1 = _mm256_fmadd_pd(d1, d1, acc1);
    }
    if (k + 4 <= count) {
        const __m256d d0 = _mm256_sub_pd(_mm256_loadu_pd(x + k), _mm256_loadu_pd(y + k));
        acc0 = _mm256_fmadd_pd(d0, d0, acc0);
        k += 4;
    }
    double sum = horizontal_sum(_mm256_add_pd(acc0, acc1));
    for (; k < count; ++k) {
        const double d = x[k] - y[k];
        sum += d * d;
    }
    return sum;
}

double norm2_avx2(const double* x, std::size_t count) noexcept { return dot(x, x, count); }

}  // namespace mnemo::linalg::kernels

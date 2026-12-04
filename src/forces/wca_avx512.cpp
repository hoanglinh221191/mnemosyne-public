// WCA kernel for AVX-512F: 8 neighbours per step through vgatherdpd, with a masked tail.
// Compiled with -mavx512f -mavx2 -mfma; see wca_kernel.hpp for why nothing here may be shared
// inline code.
#include <immintrin.h>

#include <cstddef>
#include <cstdint>

#include "forces/wca_kernel.hpp"

namespace mnemo::forces::kernels {
namespace {

struct Constants {
    __m512d lx, ly, lz, inv_lx, inv_ly, inv_lz;
    __m512d sigma2, cutoff2, epsilon, four_epsilon, twentyfour_epsilon, one, two;
};

struct Sums {
    __m512d fx, fy, fz, u;
};

inline __m512d minimum_image(__m512d d, __m512d length, __m512d inverse) noexcept {
    const __m512d images =
        _mm512_roundscale_pd(_mm512_mul_pd(d, inverse), _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
    return _mm512_fnmadd_pd(length, images, d);
}

inline void add_pairs(const WcaArgs& a, const Constants& c, __m512d xi, __m512d yi, __m512d zi, __m256i index,
                      __mmask8 valid, Sums& sums) noexcept {
    const __m512d dx = minimum_image(_mm512_sub_pd(xi, _mm512_i32gather_pd(index, a.x, 8)), c.lx, c.inv_lx);
    const __m512d dy = minimum_image(_mm512_sub_pd(yi, _mm512_i32gather_pd(index, a.y, 8)), c.ly, c.inv_ly);
    const __m512d dz = minimum_image(_mm512_sub_pd(zi, _mm512_i32gather_pd(index, a.z, 8)), c.lz, c.inv_lz);
    const __m512d r2 = _mm512_fmadd_pd(dz, dz, _mm512_fmadd_pd(dy, dy, _mm512_mul_pd(dx, dx)));
    const __mmask8 inside = _mm512_mask_cmp_pd_mask(valid, r2, c.cutoff2, _CMP_LT_OQ);
    // Lanes outside the cutoff get 1/r^2 = 0 without dividing, so every term below vanishes there.
    const __m512d inv_r2 = _mm512_maskz_div_pd(inside, c.one, r2);
    const __m512d s2 = _mm512_mul_pd(c.sigma2, inv_r2);
    const __m512d s6 = _mm512_mul_pd(_mm512_mul_pd(s2, s2), s2);
    const __m512d s12 = _mm512_mul_pd(s6, s6);
    const __m512d pair_energy = _mm512_fmadd_pd(c.four_epsilon, _mm512_sub_pd(s12, s6), c.epsilon);
    sums.u = _mm512_mask_add_pd(sums.u, inside, sums.u, pair_energy);
    const __m512d f_over_r =
        _mm512_mul_pd(_mm512_mul_pd(c.twentyfour_epsilon, _mm512_fmsub_pd(c.two, s12, s6)), inv_r2);
    sums.fx = _mm512_fmadd_pd(f_over_r, dx, sums.fx);
    sums.fy = _mm512_fmadd_pd(f_over_r, dy, sums.fy);
    sums.fz = _mm512_fmadd_pd(f_over_r, dz, sums.fz);
}

}  // namespace

double wca_avx512(const WcaArgs& a) noexcept {
    const Constants c{
        _mm512_set1_pd(a.lx),           _mm512_set1_pd(a.ly),          _mm512_set1_pd(a.lz),
        _mm512_set1_pd(a.inv_lx),       _mm512_set1_pd(a.inv_ly),      _mm512_set1_pd(a.inv_lz),
        _mm512_set1_pd(a.sigma2),       _mm512_set1_pd(a.cutoff2),     _mm512_set1_pd(a.epsilon),
        _mm512_set1_pd(4.0 * a.epsilon), _mm512_set1_pd(24.0 * a.epsilon), _mm512_set1_pd(1.0),
        _mm512_set1_pd(2.0)};
    double energy = 0.0;
    for (std::size_t i = a.begin; i < a.end; ++i) {
        const std::uint32_t* list = a.neighbors + a.offsets[i];
        const std::size_t count = a.offsets[i + 1] - a.offsets[i];
        const __m512d xi = _mm512_set1_pd(a.x[i]);
        const __m512d yi = _mm512_set1_pd(a.y[i]);
        const __m512d zi = _mm512_set1_pd(a.z[i]);
        Sums sums{_mm512_setzero_pd(), _mm512_setzero_pd(), _mm512_setzero_pd(), _mm512_setzero_pd()};
        std::size_t k = 0;
        for (; k + 8 <= count; k += 8) {
            const __m256i index = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(list + k));
            add_pairs(a, c, xi, yi, zi, index, static_cast<__mmask8>(0xFF), sums);
        }
        if (k < count) {
            const std::size_t rest = count - k;
            alignas(32) std::uint32_t index[8];
            for (std::size_t lane = 0; lane < 8; ++lane) {
                index[lane] = lane < rest ? list[k + lane] : static_cast<std::uint32_t>(i);
            }
            const auto valid = static_cast<__mmask8>((1U << rest) - 1U);
            add_pairs(a, c, xi, yi, zi, _mm256_load_si256(reinterpret_cast<const __m256i*>(index)), valid, sums);
        }
        a.fx[i] = _mm512_reduce_add_pd(sums.fx);
        a.fy[i] = _mm512_reduce_add_pd(sums.fy);
        a.fz[i] = _mm512_reduce_add_pd(sums.fz);
        energy += 0.5 * _mm512_reduce_add_pd(sums.u);
    }
    return energy;
}

}  // namespace mnemo::forces::kernels

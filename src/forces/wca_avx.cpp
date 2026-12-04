// WCA kernel for AVX without AVX2: 4 neighbours per step, loaded one by one (no gather, no FMA).
// Compiled with -mavx only; see wca_kernel.hpp for why nothing here may be shared inline code.
#include <immintrin.h>

#include <cstddef>
#include <cstdint>

#include "forces/wca_kernel.hpp"

namespace mnemo::forces::kernels {
namespace {

struct Constants {
    __m256d lx, ly, lz, inv_lx, inv_ly, inv_lz;
    __m256d sigma2, cutoff2, epsilon, four_epsilon, twentyfour_epsilon, one, two;
};

struct Sums {
    __m256d fx, fy, fz, u;
};

inline __m256d minimum_image(__m256d d, __m256d length, __m256d inverse) noexcept {
    const __m256d images = _mm256_round_pd(_mm256_mul_pd(d, inverse), _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
    return _mm256_sub_pd(d, _mm256_mul_pd(length, images));
}

inline __m256d load_lanes(const double* base, const std::uint32_t* index) noexcept {
    return _mm256_set_pd(base[index[3]], base[index[2]], base[index[1]], base[index[0]]);
}

// All-ones in the first `lanes` lanes.
inline __m256d lane_mask(std::size_t lanes) noexcept {
    return _mm256_castsi256_pd(_mm256_set_epi64x(lanes > 3 ? -1 : 0, lanes > 2 ? -1 : 0, lanes > 1 ? -1 : 0,
                                                 lanes > 0 ? -1 : 0));
}

inline double horizontal_sum(__m256d v) noexcept {
    const __m128d pair = _mm_add_pd(_mm256_castpd256_pd128(v), _mm256_extractf128_pd(v, 1));
    return _mm_cvtsd_f64(_mm_add_sd(pair, _mm_unpackhi_pd(pair, pair)));
}

inline void add_pairs(const WcaArgs& a, const Constants& c, __m256d xi, __m256d yi, __m256d zi,
                      const std::uint32_t* index, __m256d valid, Sums& sums) noexcept {
    const __m256d dx = minimum_image(_mm256_sub_pd(xi, load_lanes(a.x, index)), c.lx, c.inv_lx);
    const __m256d dy = minimum_image(_mm256_sub_pd(yi, load_lanes(a.y, index)), c.ly, c.inv_ly);
    const __m256d dz = minimum_image(_mm256_sub_pd(zi, load_lanes(a.z, index)), c.lz, c.inv_lz);
    const __m256d r2 =
        _mm256_add_pd(_mm256_add_pd(_mm256_mul_pd(dx, dx), _mm256_mul_pd(dy, dy)), _mm256_mul_pd(dz, dz));
    const __m256d inside = _mm256_and_pd(valid, _mm256_cmp_pd(r2, c.cutoff2, _CMP_LT_OQ));
    // Lanes outside the cutoff divide 1 by 1 and are then zeroed, so no lane sees 1 / 0.
    const __m256d inv_r2 = _mm256_and_pd(inside, _mm256_div_pd(c.one, _mm256_blendv_pd(c.one, r2, inside)));
    const __m256d s2 = _mm256_mul_pd(c.sigma2, inv_r2);
    const __m256d s6 = _mm256_mul_pd(_mm256_mul_pd(s2, s2), s2);
    const __m256d s12 = _mm256_mul_pd(s6, s6);
    const __m256d pair_energy =
        _mm256_add_pd(_mm256_mul_pd(c.four_epsilon, _mm256_sub_pd(s12, s6)), c.epsilon);
    sums.u = _mm256_add_pd(sums.u, _mm256_and_pd(inside, pair_energy));
    const __m256d f_over_r = _mm256_mul_pd(
        _mm256_mul_pd(c.twentyfour_epsilon, _mm256_sub_pd(_mm256_mul_pd(c.two, s12), s6)), inv_r2);
    sums.fx = _mm256_add_pd(sums.fx, _mm256_mul_pd(f_over_r, dx));
    sums.fy = _mm256_add_pd(sums.fy, _mm256_mul_pd(f_over_r, dy));
    sums.fz = _mm256_add_pd(sums.fz, _mm256_mul_pd(f_over_r, dz));
}

}  // namespace

double wca_avx(const WcaArgs& a) noexcept {
    const Constants c{
        _mm256_set1_pd(a.lx),           _mm256_set1_pd(a.ly),          _mm256_set1_pd(a.lz),
        _mm256_set1_pd(a.inv_lx),       _mm256_set1_pd(a.inv_ly),      _mm256_set1_pd(a.inv_lz),
        _mm256_set1_pd(a.sigma2),       _mm256_set1_pd(a.cutoff2),     _mm256_set1_pd(a.epsilon),
        _mm256_set1_pd(4.0 * a.epsilon), _mm256_set1_pd(24.0 * a.epsilon), _mm256_set1_pd(1.0),
        _mm256_set1_pd(2.0)};
    const __m256d all_lanes = lane_mask(4);
    double energy = 0.0;
    for (std::size_t i = a.begin; i < a.end; ++i) {
        const std::uint32_t* list = a.neighbors + a.offsets[i];
        const std::size_t count = a.offsets[i + 1] - a.offsets[i];
        const __m256d xi = _mm256_set1_pd(a.x[i]);
        const __m256d yi = _mm256_set1_pd(a.y[i]);
        const __m256d zi = _mm256_set1_pd(a.z[i]);
        Sums sums{_mm256_setzero_pd(), _mm256_setzero_pd(), _mm256_setzero_pd(), _mm256_setzero_pd()};
        std::size_t k = 0;
        for (; k + 4 <= count; k += 4) {
            add_pairs(a, c, xi, yi, zi, list + k, all_lanes, sums);
        }
        if (k < count) {
            const std::size_t rest = count - k;
            std::uint32_t index[4];
            for (std::size_t lane = 0; lane < 4; ++lane) {
                index[lane] = lane < rest ? list[k + lane] : static_cast<std::uint32_t>(i);
            }
            add_pairs(a, c, xi, yi, zi, index, lane_mask(rest), sums);
        }
        a.fx[i] = horizontal_sum(sums.fx);
        a.fy[i] = horizontal_sum(sums.fy);
        a.fz[i] = horizontal_sum(sums.fz);
        energy += 0.5 * horizontal_sum(sums.u);
    }
    return energy;
}

}  // namespace mnemo::forces::kernels

#include "forces/wca.hpp"

namespace mnemo::forces {

WcaKernel wca_kernel_for(simd::Isa isa) noexcept {
    switch (isa) {
    case simd::Isa::kAvx:
        return kernels::wca_avx;
    case simd::Isa::kAvx2:
        return kernels::wca_avx2;
    case simd::Isa::kAvx512:
        return kernels::wca_avx512;
    case simd::Isa::kScalar:
        break;
    }
    return kernels::wca_scalar;
}

WcaKernel nonbonded_kernel_for(const ForceFieldParams& params, simd::Isa isa) noexcept {
    if (!has_attraction(params)) {
        return wca_kernel_for(isa);
    }
    // An AVX-512 CPU has AVX2 too; an AVX CPU without AVX2 gets the scalar kernel.
    return isa == simd::Isa::kAvx2 || isa == simd::Isa::kAvx512 ? kernels::attraction_avx2 : kernels::attraction_scalar;
}

kernels::WcaArgs wca_args(core::State& state, const NeighborList& list, const ForceFieldParams& field,
                          std::size_t begin, std::size_t end) noexcept {
    const WcaParams& params = field.wca;
    const double cutoff = wca_cutoff(params);
    const core::Box& box = state.box;
    return kernels::WcaArgs{
        .x = state.x.data(),
        .y = state.y.data(),
        .z = state.z.data(),
        .fx = state.fx.data(),
        .fy = state.fy.data(),
        .fz = state.fz.data(),
        .offsets = list.offsets().data(),
        .neighbors = list.neighbors().data(),
        .begin = begin,
        .end = end,
        .lx = box.lx,
        .ly = box.ly,
        .lz = box.lz,
        .inv_lx = box.inv_lx,
        .inv_ly = box.inv_ly,
        .inv_lz = box.inv_lz,
        .epsilon = params.epsilon,
        .sigma2 = params.sigma * params.sigma,
        .cutoff2 = cutoff * cutoff,
        .lambda = field.attraction.lambda,
        .attraction_cutoff2 = field.attraction.cutoff * field.attraction.cutoff,
        .attraction_shift = attraction_shift(field),
    };
}

}  // namespace mnemo::forces

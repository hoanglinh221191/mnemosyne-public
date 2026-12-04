#pragma once

#include <cstddef>
#include <cstdint>

// Plain declarations shared by the WCA kernels. The kernel files are compiled with different -m
// flags, so this header must stay free of inline functions: an inline function compiled with AVX in
// one file could be the copy the linker keeps for every caller, including on CPUs without AVX.
namespace mnemo::forces::kernels {

// One pass over beads [begin, end) with a full neighbour list (every pair listed from both sides).
// The kernel stores (does not add) the WCA force on each bead of the range and returns half the pair
// energy of those beads, so the returns of all ranges add up to the total WCA energy.
struct WcaArgs {
    const double* x;
    const double* y;
    const double* z;
    double* fx;
    double* fy;
    double* fz;
    const std::uint32_t* offsets;
    const std::uint32_t* neighbors;
    std::size_t begin;
    std::size_t end;
    double lx;
    double ly;
    double lz;
    double inv_lx;
    double inv_ly;
    double inv_lz;
    double epsilon;
    double sigma2;   // sigma^2
    double cutoff2;  // (2^(1/6) sigma)^2
    // Read by the attraction kernels only (forces/params.hpp, AttractionParams): the pair is the Lennard-Jones
    // pair with U_LJ + (1 - lambda) epsilon inside the WCA core and lambda U_LJ outside it, both minus
    // attraction_shift = lambda U_LJ(r_c), up to attraction_cutoff2 = r_c^2.
    double lambda;
    double attraction_cutoff2;
    double attraction_shift;
};

double wca_scalar(const WcaArgs& args) noexcept;
double wca_avx(const WcaArgs& args) noexcept;     // AVX: 4 lanes, gathers by scalar loads
double wca_avx2(const WcaArgs& args) noexcept;    // AVX2 + FMA: 4 lanes, hardware gathers
double wca_avx512(const WcaArgs& args) noexcept;  // AVX-512F: 8 lanes, masked tail

// WCA plus the attraction. AVX CPUs use the scalar kernel and AVX-512 CPUs the AVX2 one: those paths could not be
// tested on the development machines.
double attraction_scalar(const WcaArgs& args) noexcept;
double attraction_avx2(const WcaArgs& args) noexcept;

}  // namespace mnemo::forces::kernels

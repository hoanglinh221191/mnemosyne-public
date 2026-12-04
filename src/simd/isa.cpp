#include "simd/isa.hpp"

#include <initializer_list>
#include <stdexcept>
#include <string>

#if defined(__x86_64__) || defined(__i386__)
#include <cpuid.h>
#endif

namespace mnemo::simd {
namespace {

constexpr std::initializer_list<Isa> kAllIsas = {Isa::kScalar, Isa::kAvx, Isa::kAvx2, Isa::kAvx512};

#if defined(__x86_64__) || defined(__i386__)
struct CpuidRegisters {
    unsigned int eax = 0;
    unsigned int ebx = 0;
    unsigned int ecx = 0;
    unsigned int edx = 0;
};

bool read_cpuid(unsigned int leaf, unsigned int subleaf, CpuidRegisters& out) noexcept {
    return __get_cpuid_count(leaf, subleaf, &out.eax, &out.ebx, &out.ecx, &out.edx) != 0;
}

// XCR0: the register states the OS saves on a context switch.
unsigned long long read_xcr0() noexcept {
    unsigned int eax = 0;
    unsigned int edx = 0;
    __asm__ volatile("xgetbv" : "=a"(eax), "=d"(edx) : "c"(0));
    return (static_cast<unsigned long long>(edx) << 32U) | eax;
}
#endif

}  // namespace

CpuFeatures detect_cpu_features() noexcept {
    CpuFeatures features;
#if defined(__x86_64__) || defined(__i386__)
    CpuidRegisters leaf1;
    if (!read_cpuid(1U, 0U, leaf1) || (leaf1.ecx & (1U << 27U)) == 0U) {  // no OSXSAVE, no AVX state
        return features;
    }
    const unsigned long long xcr0 = read_xcr0();
    const bool ymm_state = (xcr0 & 0x6ULL) == 0x6ULL;    // XMM and YMM
    const bool zmm_state = (xcr0 & 0xE6ULL) == 0xE6ULL;  // plus opmask, ZMM_Hi256 and Hi16_ZMM
    features.avx = ymm_state && (leaf1.ecx & (1U << 28U)) != 0U;
    features.fma = ymm_state && (leaf1.ecx & (1U << 12U)) != 0U;
    CpuidRegisters leaf7;
    if (read_cpuid(7U, 0U, leaf7)) {
        features.avx2 = ymm_state && (leaf7.ebx & (1U << 5U)) != 0U;
        features.avx512f = zmm_state && (leaf7.ebx & (1U << 16U)) != 0U;
    }
#endif
    return features;
}

bool supports(const CpuFeatures& features, Isa isa) noexcept {
    switch (isa) {
    case Isa::kScalar:
        return true;
    case Isa::kAvx:
        return features.avx;
    case Isa::kAvx2:
        return features.avx2 && features.fma;
    case Isa::kAvx512:
        return features.avx512f && features.avx2 && features.fma;
    }
    return false;
}

Isa best_isa(const CpuFeatures& features) noexcept {
    for (const Isa isa : {Isa::kAvx512, Isa::kAvx2, Isa::kAvx}) {
        if (supports(features, isa)) {
            return isa;
        }
    }
    return Isa::kScalar;
}

std::vector<Isa> supported_isas(const CpuFeatures& features) {
    std::vector<Isa> isas;
    for (const Isa isa : kAllIsas) {
        if (supports(features, isa)) {
            isas.push_back(isa);
        }
    }
    return isas;
}

std::string_view isa_name(Isa isa) noexcept {
    switch (isa) {
    case Isa::kScalar:
        return "scalar";
    case Isa::kAvx:
        return "avx";
    case Isa::kAvx2:
        return "avx2";
    case Isa::kAvx512:
        return "avx512";
    }
    return "unknown";
}

std::optional<Isa> parse_isa(std::string_view name) noexcept {
    for (const Isa isa : kAllIsas) {
        if (name == isa_name(isa)) {
            return isa;
        }
    }
    return std::nullopt;
}

Isa resolve_isa(std::string_view name, const CpuFeatures& features) {
    if (name == "auto") {
        return best_isa(features);
    }
    const std::optional<Isa> isa = parse_isa(name);
    if (!isa) {
        throw std::invalid_argument(
            "unknown SIMD path '" + std::string(name) + "'; use auto, scalar, avx, avx2 or avx512");
    }
    if (!supports(features, *isa)) {
        throw std::invalid_argument("this CPU does not support the " + std::string(name) + " path");
    }
    return *isa;
}

}  // namespace mnemo::simd

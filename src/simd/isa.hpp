#pragma once

#include <optional>
#include <string_view>
#include <vector>

namespace mnemo::simd {

// Instruction sets that have a kernel. kAvx2 also needs FMA; kAvx512 is AVX-512F plus AVX2 and FMA.
enum class Isa : unsigned char { kScalar, kAvx, kAvx2, kAvx512 };

struct CpuFeatures {
    bool avx = false;
    bool avx2 = false;
    bool fma = false;
    bool avx512f = false;
};

// CPUID, gated on the OS having enabled the AVX (and AVX-512) register state.
[[nodiscard]] CpuFeatures detect_cpu_features() noexcept;
[[nodiscard]] bool supports(const CpuFeatures& features, Isa isa) noexcept;
[[nodiscard]] Isa best_isa(const CpuFeatures& features) noexcept;
// Every Isa the CPU supports, scalar first.
[[nodiscard]] std::vector<Isa> supported_isas(const CpuFeatures& features);
[[nodiscard]] std::string_view isa_name(Isa isa) noexcept;
[[nodiscard]] std::optional<Isa> parse_isa(std::string_view name) noexcept;
// "auto" gives best_isa(); throws std::invalid_argument for an unknown name or an ISA the CPU lacks.
[[nodiscard]] Isa resolve_isa(std::string_view name, const CpuFeatures& features);

}  // namespace mnemo::simd

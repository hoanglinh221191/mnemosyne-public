#include <string>

#include "app/commands.hpp"
#include "core/output.hpp"
#include "core/version.hpp"
#include "exec/executor.hpp"
#include "simd/isa.hpp"

namespace mnemo::app {

int run_info(const cli::Options&) {
    const simd::CpuFeatures features = simd::detect_cpu_features();
    std::string paths;
    for (const simd::Isa isa : simd::supported_isas(features)) {
        paths += paths.empty() ? "" : " ";
        paths += simd::isa_name(isa);
    }
    print_line("MNEMOSYNE {}", kVersion);
#if defined(__VERSION__)
    print_line("compiler          {}", __VERSION__);
#endif
    print_line("hardware threads  {}", exec::Executor::hardware_threads());
    print_line("cpu features      avx={} avx2={} fma={} avx512f={}", features.avx, features.avx2, features.fma,
               features.avx512f);
    print_line("simd paths        {}", paths);
    print_line("auto picks        {}", simd::isa_name(simd::best_isa(features)));
    return 0;
}

}  // namespace mnemo::app

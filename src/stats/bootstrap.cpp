#include "stats/bootstrap.hpp"

#include <array>
#include <stdexcept>

#include "rng/philox.hpp"

namespace mnemo::stats {
namespace {

constexpr std::uint32_t kBootstrapStream = 0x424F4F31U;  // "BOO1"

}  // namespace

std::vector<std::uint32_t> philox_bootstrap_indices(std::uint64_t seed, std::size_t nboot, std::size_t replicas) {
    if (replicas == 0 || replicas > 0xFFFFFFFFULL) {
        throw std::invalid_argument("bootstrap: the number of replicas must lie in [1, 2^32 - 1]");
    }
    const auto n = static_cast<std::uint32_t>(replicas);
    const rng::PhiloxKey key = rng::philox_key(seed, kBootstrapStream);
    const std::uint32_t threshold = (0U - n) % n;  // 2^32 mod n
    std::vector<std::uint32_t> out(nboot * replicas);
    for (std::size_t b = 0; b < nboot; ++b) {
        std::uint32_t block = 0;
        rng::PhiloxCounter words{};
        std::size_t used = 4;
        const auto next = [&] {
            if (used == 4) {
                words = rng::philox4x32_10(
                    {block++, static_cast<std::uint32_t>(b), static_cast<std::uint32_t>(b >> 32U), 0U}, key);
                used = 0;
            }
            return words[used++];
        };
        for (std::size_t r = 0; r < replicas; ++r) {
            std::uint64_t m = static_cast<std::uint64_t>(next()) * n;
            while (static_cast<std::uint32_t>(m) < threshold) {
                m = static_cast<std::uint64_t>(next()) * n;
            }
            out[b * replicas + r] = static_cast<std::uint32_t>(m >> 32U);
        }
    }
    return out;
}

}  // namespace mnemo::stats

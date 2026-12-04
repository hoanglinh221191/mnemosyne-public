#include "analysis/shuffle.hpp"

#include <algorithm>
#include <numeric>
#include <utility>

#include "rng/pcg32.hpp"

namespace mnemo::analysis {

void deal(std::span<std::uint32_t> dealt, std::uint64_t seed, std::uint64_t k) {
    rng::Pcg32 random(seed, k);
    std::iota(dealt.begin(), dealt.end(), 0U);
    for (auto i = static_cast<std::uint32_t>(dealt.size()); i > 1; --i) {  // Fisher-Yates
        const auto j = std::min(i - 1, static_cast<std::uint32_t>(random.next_unit() * static_cast<double>(i)));
        std::swap(dealt[i - 1], dealt[j]);
    }
}

}  // namespace mnemo::analysis

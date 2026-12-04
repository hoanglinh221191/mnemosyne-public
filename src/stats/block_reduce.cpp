#include "stats/block_reduce.hpp"

#include <algorithm>

namespace mnemo::stats {

std::vector<double> block_reduce(std::size_t rows, std::size_t width, exec::Executor& executor,
                                 const std::function<void(std::size_t, std::size_t, double*)>& body) {
    const std::size_t blocks = (rows + kReduceBlock - 1) / kReduceBlock;
    if (blocks == 0) {
        return std::vector<double>(width, 0.0);
    }
    std::vector<double> partial(blocks * width, 0.0);
    executor.for_each_dynamic(blocks, [&](std::size_t b, std::size_t) {
        const std::size_t begin = b * kReduceBlock;
        body(begin, std::min(rows, begin + kReduceBlock), partial.data() + b * width);
    });
    for (std::size_t stride = 1; stride < blocks; stride *= 2) {
        for (std::size_t i = 0; i + stride < blocks; i += 2 * stride) {
            double* into = partial.data() + i * width;
            const double* from = partial.data() + (i + stride) * width;
            for (std::size_t k = 0; k < width; ++k) {
                into[k] += from[k];
            }
        }
    }
    partial.resize(width);
    return partial;
}

}  // namespace mnemo::stats

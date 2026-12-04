#pragma once

#include <cstddef>
#include <functional>
#include <vector>

#include "exec/executor.hpp"

namespace mnemo::stats {

// Rows per block of block_reduce: fixed, so that the blocks, and with them every sum, are the same for any number
// of threads.
inline constexpr std::size_t kReduceBlock = 4096;

// `width` sums over rows [0, rows): body(begin, end, acc) adds the rows begin..end-1 into acc (width doubles, zeroed
// before each block), in row order. Blocks of kReduceBlock rows are spread over the executor; their partial sums
// are then combined pairwise in a fixed tree over the block index (block 2i takes block 2i + 1, then 4i takes
// 4i + 2, ...). The result depends on the rows and the body only, never on the thread count, and its rounding
// error grows like log2(rows / kReduceBlock) plus that of one block.
[[nodiscard]] std::vector<double> block_reduce(std::size_t rows, std::size_t width, exec::Executor& executor,
                                               const std::function<void(std::size_t, std::size_t, double*)>& body);

}  // namespace mnemo::stats

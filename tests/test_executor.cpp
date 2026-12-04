#include <atomic>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "exec/executor.hpp"
#include "test_framework.hpp"

namespace mnemo {

MNEMO_TEST(executor_runs_every_worker_once) {
    for (const std::size_t team : {1U, 2U, 5U}) {
        exec::Executor executor(team);
        CHECK(executor.size() == team);
        std::vector<int> calls(team, 0);
        executor.run([&](std::size_t worker) { ++calls[worker]; });
        for (const int count : calls) {
            CHECK(count == 1);
        }
    }
}

MNEMO_TEST(executor_blocks_cover_each_index_once) {
    for (const std::size_t team : {1U, 3U, 4U}) {
        exec::Executor executor(team);
        for (const std::size_t count : {0U, 1U, 7U, 64U, 1000U}) {
            for (const std::size_t blocks : {1U, 3U, 64U}) {
                std::vector<int> hits(count, 0);
                std::vector<int> block_seen(blocks, 0);
                executor.for_blocks(count, blocks, [&](std::size_t begin, std::size_t end, std::size_t block) {
                    ++block_seen[block];
                    for (std::size_t i = begin; i < end; ++i) {
                        ++hits[i];
                    }
                });
                for (const int h : hits) {
                    CHECK(h == 1);
                }
                for (const int b : block_seen) {
                    CHECK(b == 1);
                }
            }
        }
    }
}

MNEMO_TEST(executor_block_bounds_are_balanced) {
    // 10 items in 4 blocks: 3, 3, 2, 2.
    CHECK(exec::Executor::block_begin(10, 4, 0) == 0);
    CHECK(exec::Executor::block_begin(10, 4, 1) == 3);
    CHECK(exec::Executor::block_begin(10, 4, 2) == 6);
    CHECK(exec::Executor::block_begin(10, 4, 3) == 8);
    CHECK(exec::Executor::block_begin(10, 4, 4) == 10);
}

MNEMO_TEST(executor_rethrows_a_worker_exception_and_stays_usable) {
    exec::Executor executor(4);
    CHECK_THROWS(executor.run([](std::size_t worker) {
        if (worker == 2) {
            throw std::runtime_error("worker 2 failed");
        }
    }),
                 std::runtime_error);
    std::atomic<int> calls{0};
    executor.run([&](std::size_t) { calls.fetch_add(1); });
    CHECK(calls.load() == 4);
}

MNEMO_TEST(executor_rejects_nested_dispatch) {
    exec::Executor executor(2);
    CHECK_THROWS(executor.run([&](std::size_t) { executor.run([](std::size_t) {}); }), std::logic_error);
    std::atomic<int> calls{0};
    executor.run([&](std::size_t) { calls.fetch_add(1); });
    CHECK(calls.load() == 2);
}

MNEMO_TEST(executor_survives_many_dispatches) {
    exec::Executor executor(4);
    std::vector<std::size_t> hits(4, 0);
    constexpr std::size_t kRounds = 20000;
    for (std::size_t round = 0; round < kRounds; ++round) {
        executor.run([&](std::size_t worker) { ++hits[worker]; });
    }
    for (const std::size_t h : hits) {
        CHECK(h == kRounds);
    }
}

MNEMO_TEST(executor_dynamic_items_run_once) {
    exec::Executor executor(3);
    std::vector<std::atomic<int>> runs(500);
    executor.for_each_dynamic(runs.size(), [&](std::size_t item, std::size_t) { runs[item].fetch_add(1); });
    for (const std::atomic<int>& r : runs) {
        CHECK(r.load() == 1);
    }
}

}  // namespace mnemo

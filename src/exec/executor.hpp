#pragma once

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <memory>
#include <thread>
#include <type_traits>
#include <vector>

namespace mnemo::exec {

// A fixed team of threads built on std::jthread. The calling thread is worker 0, so a team of one
// starts no thread. Each dispatch (run, for_blocks, for_each_dynamic) returns only after every worker
// has finished it, then rethrows the first worker exception in worker order. Dispatches cannot be
// nested: a task that dispatches on its own executor gets std::logic_error.
class Executor {
public:
    explicit Executor(std::size_t workers);
    ~Executor();

    Executor(const Executor&) = delete;
    Executor& operator=(const Executor&) = delete;

    [[nodiscard]] std::size_t size() const noexcept { return workers_; }

    // Hardware threads the system reports, at least 1.
    [[nodiscard]] static std::size_t hardware_threads() noexcept;

    // Calls task(worker) once on every worker.
    template <class Task>
    void run(Task&& task) {
        using Callable = std::remove_reference_t<Task>;
        Callable* callable = std::addressof(task);
        dispatch([](void* context, std::size_t worker) { (*static_cast<Callable*>(context))(worker); },
                 const_cast<void*>(static_cast<const void*>(callable)));
    }

    // Splits [0, count) into `blocks` contiguous blocks fixed by count and blocks alone, and calls
    // body(begin, end, block) for each; block b runs on worker b % size(). The blocks do not depend on
    // the team size, so per-block results summed in block order do not depend on it either.
    template <class Body>
    void for_blocks(std::size_t count, std::size_t blocks, Body&& body) {
        run([&](std::size_t worker) {
            for (std::size_t block = worker; block < blocks; block += workers_) {
                body(block_begin(count, blocks, block), block_begin(count, blocks, block + 1), block);
            }
        });
    }

    // Hands items 0..count-1 to whichever worker is free: for independent jobs such as replicas,
    // whose results do not depend on the worker that ran them.
    template <class Job>
    void for_each_dynamic(std::size_t count, Job&& job) {
        std::atomic<std::size_t> next{0};
        run([&](std::size_t worker) {
            for (std::size_t item = next.fetch_add(1, std::memory_order_relaxed); item < count;
                 item = next.fetch_add(1, std::memory_order_relaxed)) {
                job(item, worker);
            }
        });
    }

    // First index of block `block` when [0, count) is split into `blocks` near-equal blocks.
    [[nodiscard]] static constexpr std::size_t block_begin(std::size_t count, std::size_t blocks,
                                                           std::size_t block) noexcept {
        if (blocks == 0) {
            return 0;
        }
        return block * (count / blocks) + std::min(block, count % blocks);
    }

private:
    using TaskFn = void (*)(void*, std::size_t);

    void dispatch(TaskFn task, void* context);
    void worker_loop(std::size_t worker);
    void stop_workers() noexcept;

    std::size_t workers_ = 1;
    TaskFn task_ = nullptr;
    void* context_ = nullptr;
    bool dispatching_ = false;
    std::atomic<std::uint64_t> generation_{0};
    std::atomic<std::size_t> pending_{0};
    std::atomic<bool> stopping_{false};
    std::vector<std::exception_ptr> errors_;
    // Last member: the threads start after every other member exists and are joined before any of
    // them is destroyed.
    std::vector<std::jthread> threads_;
};

}  // namespace mnemo::exec

#include "exec/executor.hpp"

#include <stdexcept>

namespace mnemo::exec {

Executor::Executor(std::size_t workers) : workers_(std::max<std::size_t>(workers, 1)), errors_(workers_) {
    threads_.reserve(workers_ - 1);
    try {
        for (std::size_t worker = 1; worker < workers_; ++worker) {
            threads_.emplace_back([this, worker] { worker_loop(worker); });
        }
    } catch (...) {
        stop_workers();
        throw;
    }
}

Executor::~Executor() { stop_workers(); }

std::size_t Executor::hardware_threads() noexcept {
    const unsigned int count = std::thread::hardware_concurrency();
    return count == 0 ? 1 : count;
}

void Executor::stop_workers() noexcept {
    stopping_.store(true, std::memory_order_relaxed);
    generation_.fetch_add(1, std::memory_order_release);
    generation_.notify_all();
    threads_.clear();  // std::jthread joins
}

void Executor::worker_loop(std::size_t worker) {
    std::uint64_t seen = 0;
    for (;;) {
        // A new generation is published only after every worker finished the previous one, so each
        // wake-up here is exactly one dispatch (or the stop signal).
        generation_.wait(seen, std::memory_order_acquire);
        seen = generation_.load(std::memory_order_acquire);
        if (stopping_.load(std::memory_order_relaxed)) {
            return;
        }
        try {
            task_(context_, worker);
        } catch (...) {
            errors_[worker] = std::current_exception();
        }
        if (pending_.fetch_sub(1, std::memory_order_acq_rel) == 1) {
            pending_.notify_one();
        }
    }
}

void Executor::dispatch(TaskFn task, void* context) {
    if (dispatching_) {
        throw std::logic_error("Executor dispatches cannot be nested");
    }
    dispatching_ = true;
    task_ = task;
    context_ = context;
    if (workers_ > 1) {
        pending_.store(workers_ - 1, std::memory_order_relaxed);
        generation_.fetch_add(1, std::memory_order_release);
        generation_.notify_all();
    }
    try {
        task(context, 0);
    } catch (...) {
        errors_[0] = std::current_exception();
    }
    if (workers_ > 1) {
        for (std::size_t left = pending_.load(std::memory_order_acquire); left != 0;
             left = pending_.load(std::memory_order_acquire)) {
            pending_.wait(left, std::memory_order_acquire);
        }
    }
    dispatching_ = false;

    std::exception_ptr first;
    for (std::exception_ptr& error : errors_) {
        if (error && !first) {
            first = error;
        }
        error = nullptr;
    }
    if (first) {
        std::rethrow_exception(first);
    }
}

}  // namespace mnemo::exec

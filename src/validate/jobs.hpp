#pragma once

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <functional>
#include <mutex>
#include <string>
#include <string_view>
#include <vector>

#include "cli/options.hpp"
#include "validate/cases.hpp"

namespace mnemo::validate {

// validate.log in the output directory, and stdout; safe to use from several threads.
class ValidationLog {
public:
    explicit ValidationLog(const std::filesystem::path& path);

    void line(std::string_view text);

private:
    std::mutex mutex_;
    std::ofstream file_;
};

struct Job {
    std::string label;
    double cost = 1.0;  // relative; the longest jobs start first
    std::function<void()> work;
};

// Runs every job on up to `threads` threads; a failed job is logged and the others go on. Returns the
// labels of the jobs that failed.
[[nodiscard]] std::vector<std::string> run_jobs(std::vector<Job> jobs, std::size_t threads, ValidationLog& log);

// Starts the run in options.out_dir, or continues it from its newest checkpoint (a finished run returns at
// once). A directory holding a run that never wrote a checkpoint is cleared and started again, and a lock
// left inside it is removed: the caller holds the lock of the validation directory, so no other run can be
// using it.
void run_or_continue(cli::Options options, ValidationLog& log);

[[nodiscard]] std::filesystem::path replica_dir(const std::filesystem::path& out, const RunSet& runs,
                                                std::size_t replica);
[[nodiscard]] cli::Options replica_options(const std::filesystem::path& out, const RunSet& runs, std::size_t replica);

}  // namespace mnemo::validate

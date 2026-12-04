#include "validate/jobs.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <exception>
#include <format>
#include <stdexcept>
#include <thread>

#include "app/commands.hpp"
#include "core/output.hpp"
#include "io/checkpoint.hpp"

namespace mnemo::validate {

ValidationLog::ValidationLog(const std::filesystem::path& path) : file_(path, std::ios::app) {
    if (!file_) {
        throw std::runtime_error(std::format("cannot write {}", path.string()));
    }
}

void ValidationLog::line(std::string_view text) {
    const std::lock_guard lock(mutex_);
    print_line("{}", text);
    file_ << text << '\n';
    file_.flush();
}

std::vector<std::string> run_jobs(std::vector<Job> jobs, std::size_t threads, ValidationLog& log) {
    std::stable_sort(jobs.begin(), jobs.end(), [](const Job& a, const Job& b) { return a.cost > b.cost; });
    std::atomic<std::size_t> next{0};
    std::atomic<std::size_t> done{0};
    std::mutex failed_mutex;
    std::vector<std::string> failed;
    const auto begin = std::chrono::steady_clock::now();
    const auto worker = [&] {
        for (std::size_t i = next++; i < jobs.size(); i = next++) {
            const auto start = std::chrono::steady_clock::now();
            try {
                jobs[i].work();
                const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
                const double total = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
                log.line(std::format("# job {} done in {:.0f} s ({} of {}, {:.0f} s since the start)", jobs[i].label,
                                     seconds, ++done, jobs.size(), total));
            } catch (const std::exception& error) {
                log.line(std::format("# job {} FAILED: {}", jobs[i].label, error.what()));
                const std::lock_guard lock(failed_mutex);
                failed.push_back(jobs[i].label);
            }
        }
    };
    {
        std::vector<std::jthread> pool;
        for (std::size_t t = 1; t < std::min(std::max<std::size_t>(threads, 1), jobs.size()); ++t) {
            pool.emplace_back(worker);
        }
        worker();
    }
    return failed;
}

void run_or_continue(cli::Options options, ValidationLog& log) {
    const std::filesystem::path dir(options.out_dir);
    if (std::filesystem::exists(dir / "mnemo.lock")) {
        std::filesystem::remove_all(dir / "mnemo.lock");
        log.line(std::format("# removed the lock an interrupted validation left in {}", dir.string()));
    }
    const bool has_checkpoint = std::filesystem::exists(dir / io::kCheckpointName) ||
                                std::filesystem::exists(dir / io::kPreviousCheckpointName);
    if (has_checkpoint) {
        options.continue_run = true;
    } else if (std::filesystem::exists(dir) && !std::filesystem::is_empty(dir)) {
        std::filesystem::remove_all(dir);
        log.line(std::format("# cleared {}: its run stopped before its first checkpoint", dir.string()));
    }
    std::filesystem::create_directories(dir);
    if (app::run_md(options) != 0) {
        throw std::runtime_error(std::format("the run in {} failed", dir.string()));
    }
}

std::filesystem::path replica_dir(const std::filesystem::path& out, const RunSet& runs, std::size_t replica) {
    return out / "runs" / runs.name / std::format("r{}", replica);
}

cli::Options replica_options(const std::filesystem::path& out, const RunSet& runs, std::size_t replica) {
    cli::Options options = runs.options;
    options.command = cli::Command::kRun;
    options.quiet = true;
    options.seed = runs.seed_base + runs.seed_offset + replica;
    options.out_dir = replica_dir(out, runs, replica).string();
    return options;
}

}  // namespace mnemo::validate

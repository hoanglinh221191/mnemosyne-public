// -risk-rows: the risk set of the second link for a set of runs (docs/analysis.md, "Second link: risk set,
// anchors and resistances"). Each run gets risk_rows.mnm (and with -risk-npy the same rows as .npy columns in npy/)
// in -out, at the run's path relative to the runs' common parent; risk_rows_summary.csv lists every run and its
// checks. Runs are spread over the threads when there are at least as many runs as threads, frames otherwise; the
// rows are the same either way.
#include <algorithm>
#include <chrono>
#include <cstddef>
#include <exception>
#include <filesystem>
#include <format>
#include <fstream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

#include "analysis/risk/risk_rows.hpp"
#include "analysis/risk/rows_file.hpp"
#include "app/analyze_order.hpp"
#include "app/commands.hpp"
#include "app/risk_paths.hpp"
#include "core/output.hpp"
#include "exec/executor.hpp"
#include "linalg/spd.hpp"
#include "simd/isa.hpp"

namespace mnemo::app {
namespace {

struct RunResult {
    std::string name;  // the relative path; the run's own path when it is the only run (and writes to -out itself)
    analysis::risk::RowChecks checks;
    std::size_t hits = 0;
    double seconds = 0.0;
    std::string error;
};

RunResult rows_of_run(const std::filesystem::path& dir, const std::filesystem::path& relative, const cli::Options& options,
                      const analysis::risk::RowParams& params, const linalg::SpdKernels& kernels,
                      exec::Executor& executor) {
    RunResult result;
    result.name = relative.empty() ? dir.generic_string() : relative.generic_string();
    const auto start = std::chrono::steady_clock::now();
    try {
        const analysis::risk::RunRows rows = analysis::risk::extract_risk_rows(dir, params, kernels, executor);
        const std::filesystem::path out = std::filesystem::path(options.out_dir) / relative;
        std::filesystem::create_directories(out);
        analysis::risk::write_rows_file(out / "risk_rows.mnm", rows);
        if (options.risk.npy) {
            analysis::risk::write_rows_npy(out / "npy", rows);
        }
        result.checks = rows.checks;
        for (const analysis::risk::FrameRows& frame : rows.frames) {
            for (const analysis::risk::RiskRow& row : frame.rows) {
                result.hits += row.hit;
            }
        }
    } catch (const std::exception& error) {
        result.error = error.what();
    }
    result.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return result;
}

}  // namespace

int run_risk_rows(const cli::Options& options) {
    const std::vector<std::filesystem::path> dirs = order_run_directories(options.risk.input);
    const std::vector<std::filesystem::path> relative = relative_run_paths(dirs);
    const simd::Isa isa = simd::resolve_isa(options.simd, simd::detect_cpu_features());
    const linalg::SpdKernels kernels = linalg::spd_kernels(isa);
    analysis::risk::RowParams params;
    params.windows.ages = options.risk.ages;
    params.windows.half = options.risk.half;
    params.windows.horizon = options.risk.horizon;
    params.weights = options.risk.weights;
    params.reference_pairs = options.risk.reference_pairs;
    params.shortest = options.risk.shortest;
    if (params.shortest && !options.risk.npy) {
        throw std::invalid_argument("-risk-d2 on needs -risk-npy on: D2 is written to the .npy columns only");
    }
    std::filesystem::create_directories(options.out_dir);

    const std::size_t threads = std::max<std::size_t>(1, options.threads);
    std::vector<RunResult> results(dirs.size());
    const auto report = [&](const RunResult& r) {
        if (options.quiet) {
            return;
        }
        if (!r.error.empty()) {
            print_line("risk rows: {}: FAILED: {}", r.name, r.error);
            return;
        }
        print_line("risk rows: {}: {} frames, {} rows, {} events, L-R2 {:.1e} on {} rows, R2 vs beads {:.1e} on {} rows, "
                   "Rayleigh {:.1e}, largest {} nodes, {:.1f} s",
                   r.name, r.checks.frames, r.checks.rows, r.hits, r.checks.tree_worst,
                   r.checks.tree_rows, r.checks.reference_worst, r.checks.reference_rows, r.checks.rayleigh_worst,
                   r.checks.largest_component, r.seconds);
        if (params.shortest) {
            print_line("risk rows: {}: D2: L-D2 {:.1e}, R2<=D2<=L {:.1e}, D2 vs beads {:.1e} on {} rows, D2 < L on {} rows",
                       r.name, r.checks.path_tree_worst, r.checks.path_order_worst, r.checks.path_reference_worst,
                       r.checks.path_reference_rows, r.checks.path_shorter_rows);
        }
    };
    if (dirs.size() >= threads && threads > 1) {
        exec::Executor executor(threads);
        executor.for_each_dynamic(dirs.size(), [&](std::size_t k, std::size_t) {
            exec::Executor single(1);
            results[k] = rows_of_run(dirs[k], relative[k], options, params, kernels, single);
        });
        for (const RunResult& r : results) {
            report(r);
        }
    } else {
        exec::Executor executor(threads);
        for (std::size_t k = 0; k < dirs.size(); ++k) {
            results[k] = rows_of_run(dirs[k], relative[k], options, params, kernels, executor);
            report(results[k]);
        }
    }

    const std::filesystem::path summary_path = std::filesystem::path(options.out_dir) / "risk_rows_summary.csv";
    std::ofstream summary(summary_path);
    if (!summary) {
        throw std::runtime_error(std::format("cannot write {}", summary_path.string()));
    }
    summary << "run,frames,rows,events,mismatched_frames,tree_rows,tree_worst,rayleigh_worst,reference_rows,"
               "reference_worst,largest_component,seconds,error\n";
    std::size_t failed = 0;
    std::size_t rows = 0;
    std::size_t hits = 0;
    for (const RunResult& r : results) {
        failed += r.error.empty() ? 0U : 1U;
        rows += r.checks.rows;
        hits += r.hits;
        summary << std::format("{},{},{},{},{},{},{:.6g},{:.6g},{},{:.6g},{},{:.3f},{}\n",
                               csv_field(r.name), r.checks.frames, r.checks.rows, r.hits,
                               r.checks.mismatched_frames, r.checks.tree_rows, r.checks.tree_worst,
                               r.checks.rayleigh_worst, r.checks.reference_rows, r.checks.reference_worst,
                               r.checks.largest_component, r.seconds, csv_field(r.error));
    }
    if (!options.quiet) {
        print_line("risk rows: {} runs ({} failed), {} rows, {} events, kernels {}, in {}", results.size(), failed, rows,
                   hits, simd::isa_name(kernels.isa), options.out_dir);
    }
    return failed == 0 ? 0 : 1;
}

}  // namespace mnemo::app

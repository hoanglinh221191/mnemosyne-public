// -risk-fit: the stratified Poisson models of the second link fitted on the rows files of -risk-rows
// (docs/analysis.md, "-risk-fit"). Writes coef.json, and coef.json.sha256 beside it, in -out. Every sum is a
// block_reduce over rows in file order, so the coefficients are the same for any -threads.
#include <chrono>
#include <cstddef>
#include <filesystem>
#include <format>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "analysis/risk/risk_fit.hpp"
#include "app/commands.hpp"
#include "app/risk_paths.hpp"
#include "core/output.hpp"
#include "exec/executor.hpp"
#include "io/json.hpp"
#include "io/sha256.hpp"

namespace mnemo::app {

int run_risk_fit(const cli::Options& options) {
    const auto start = std::chrono::steady_clock::now();
    const std::vector<analysis::risk::ModelSpec> models = analysis::risk::parse_models(options.risk.models);
    const std::vector<std::filesystem::path> files = risk_rows_files(options.risk.input);
    std::vector<std::filesystem::path> dirs;
    dirs.reserve(files.size());
    for (const std::filesystem::path& file : files) {
        dirs.push_back(file.parent_path());
    }
    const std::vector<std::filesystem::path> relative = relative_run_paths(dirs);
    std::vector<analysis::risk::RowsInput> inputs(files.size());
    for (std::size_t k = 0; k < files.size(); ++k) {
        inputs[k].path = files[k];
        inputs[k].name = relative[k].empty() ? files[k].generic_string()
                                             : (relative[k] / files[k].filename()).generic_string();
    }

    exec::Executor executor(std::max<std::size_t>(1, options.threads));
    const analysis::risk::FitData data = analysis::risk::load_fit_data(std::move(inputs), options.risk.rmin, executor);
    if (!options.quiet) {
        print_line("risk fit: {} rows files, {} rows, mismatched frames {}, L-R2 {:.1e} on {} rows, R >= {}",
                   data.inputs.size(), data.rows_total, data.mismatched_frames, data.tree_worst, data.tree_rows,
                   options.risk.rmin);
    }
    std::vector<std::string> log;
    const io::Json doc = analysis::risk::fit_risk_models(data, models, options.risk.rmin, executor, &log);
    if (!options.quiet) {
        for (const std::string& line : log) {
            print_line("risk fit: {}", line);
        }
    }

    std::filesystem::create_directories(options.out_dir);
    const std::filesystem::path path = std::filesystem::path(options.out_dir) / "coef.json";
    {
        std::ofstream out(path, std::ios::binary);
        out << doc.dump() << '\n';
        if (!out) {
            throw std::runtime_error(std::format("cannot write {}", path.string()));
        }
    }
    io::write_sha256_file(path);
    if (!options.quiet) {
        print_line("risk fit: wrote {} (sha256 {}) in {:.1f} s", path.generic_string(), io::sha256_file(path),
                   std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    }
    return 0;
}

}  // namespace mnemo::app

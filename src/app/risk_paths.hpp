#pragma once

#include <filesystem>
#include <vector>

namespace mnemo::app {

// Each path relative to the deepest directory that holds them all (empty for a single path), so that outputs
// under -out keep the layout of the inputs: runs_p1/r12/quench_a and runs_p1/r13/quench_a give r12/quench_a and
// r13/quench_a. Throws std::invalid_argument when a path appears twice.
[[nodiscard]] std::vector<std::filesystem::path> relative_run_paths(const std::vector<std::filesystem::path>& paths);

// The rows files of -risk-fit and -risk-score: risk_rows.mnm anywhere below a directory (sorted), or the files a
// list names (one per line, # comments, relative to the list's directory; a directory entry means its
// risk_rows.mnm).
[[nodiscard]] std::vector<std::filesystem::path> risk_rows_files(const std::filesystem::path& source);

}  // namespace mnemo::app

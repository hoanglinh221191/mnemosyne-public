#pragma once

#include <filesystem>
#include <string>

#include "cli/options.hpp"

namespace mnemo::app {

// stress_acf.csv in `out` from dir/stress.mnm, when the run wrote one: the stress relaxation G(t) of the stretch
// that starts options.stress_skip tau0 after the first row, up to a lag of options.stress_lag tau0 (a quarter of
// the stretch when 0). Returns the summary lines for the terminal (a note alone when the stretch has fewer than
// three rows), or an empty string without stress.mnm.
[[nodiscard]] std::string analyze_stress(const std::filesystem::path& dir, const std::filesystem::path& out,
                                         const cli::Options& options);

}  // namespace mnemo::app

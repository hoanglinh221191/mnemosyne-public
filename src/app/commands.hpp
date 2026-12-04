#pragma once

#include "cli/options.hpp"

namespace mnemo::app {

// Each command returns the process exit code.
// The exit code of -run when -max-hours stopped it before -steps; -continue goes on from its checkpoint.
inline constexpr int kExitTimeLimit = 3;

int run_info(const cli::Options& options);
int run_bench_forces(const cli::Options& options);
int run_md(const cli::Options& options);
int run_export(const cli::Options& options);
int run_analyze(const cli::Options& options);
int run_validate(const cli::Options& options);
int run_order_survival(const cli::Options& options);
int run_order_thresholds(const cli::Options& options);
int run_order_endpoints(const cli::Options& options);
int run_strain_response(const cli::Options& options);
int run_risk_rows(const cli::Options& options);
int run_risk_fit(const cli::Options& options);
int run_risk_score(const cli::Options& options);

}  // namespace mnemo::app

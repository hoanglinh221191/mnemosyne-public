#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "analysis/risk/risk_fit.hpp"
#include "exec/executor.hpp"
#include "io/json.hpp"

namespace mnemo::analysis::risk {

// The locked models -risk-score reads from a coefficient file, in this order.
inline constexpr std::array<std::string_view, 5> kScoreModels{"M0", "ML", "MR2", "ML+R2", "MR"};

// Bins of the linear predictor eta of ML, for the calibration slopes of the bootstrap resamples: bin
// floor((eta - kEtaLow) / kEtaWidth) of kEtaBins. An eta outside them is an error.
inline constexpr double kEtaLow = -30.0;
inline constexpr double kEtaWidth = 0.002;
inline constexpr std::size_t kEtaBins = 17500;

// Bin edges of Lraw for the descriptive tables: bin i holds kLrawEdges[i] <= Lraw < kLrawEdges[i + 1]; rows from the
// last edge up are in no bin.
inline constexpr std::array<std::uint32_t, 13> kLrawEdges{0, 10, 14, 18, 22, 26, 30, 36, 43, 50, 60, 80, 200};

struct ScoreParams {
    double rmin = 10.0;                    // the domain: R(w) >= rmin
    std::array<double, 2> oe_band{0.8, 1.25};
    std::array<double, 2> b_band{0.8, 1.2};
    std::size_t min_events = 300;          // T2: fewer events in a group leave it undecided
};

struct LockedModel {
    std::vector<double> alpha;  // kStrata intercepts, -inf for a stratum without one (null in the file)
    std::vector<double> beta;
    std::vector<Term> terms;
};

struct LockedCell {
    double lraw_max = 0.0;  // the largest Lraw of the fit rows: the main domain ends there
    std::array<LockedModel, kScoreModels.size()> models;
};

// The "fits" part of a coefficient file (-risk-fit's coef.json, or a lock's file of the same layout).
struct LockedFits {
    std::vector<std::string> w_keys;             // in the file's order
    std::vector<std::string> age_keys;           // in the file's order; every w has the same ages
    std::vector<std::vector<LockedCell>> cells;  // [w][age]
};

// Reads the locked fits. Throws std::invalid_argument when a model of kScoreModels is missing, a w has other ages,
// or an entry is malformed.
[[nodiscard]] LockedFits read_locked_fits(const io::Json& coef);

// counts[b * replicas + r]: how many times replica r is drawn in resample b, from nboot x replicas indices.
// Throws std::invalid_argument for an index outside [0, replicas).
[[nodiscard]] std::vector<double> bootstrap_counts(std::span<const std::int64_t> indices, std::size_t nboot,
                                                   std::size_t replicas);

// The 2.5 % and 97.5 % quantiles (type 7) of the values; NaN for both when a value is NaN or there is none.
[[nodiscard]] std::array<double, 2> percentile_interval(std::vector<double> values);

// T1: PASS when the O/E interval lies inside its band, the b interval inside its band and the gain interval above 0;
// FAIL when the O/E or the b interval lies wholly outside its band; INCONCLUSIVE otherwise.
[[nodiscard]] std::string t1_decision(const std::array<double, 2>& oe_ci, const std::array<double, 2>& b_ci,
                                      const std::array<double, 2>& gain_ci, const ScoreParams& params);

// T2: INCONCLUSIVE below params.min_events events, else "positive" (interval above 0), "negative" (below 0) or
// "not separated from 0".
[[nodiscard]] std::string t2_verdict(double events, const std::array<double, 2>& gain_ci, const ScoreParams& params);

struct ScoreSystem {
    std::string name;
    std::vector<RowsInput> replicas;  // in bootstrap order
};

// Scores one system at the w_index-th w of the locked fits (docs/analysis.md, "-risk-score"): replicas are read in
// parallel and pooled in their order; bootstrap sums are counts @ per-replica sums. Throws when a rows file differs
// from the lock in its ages or w, or holds frames that differ from the event replay.
[[nodiscard]] io::Json score_system(const ScoreSystem& system, const LockedFits& fits, std::size_t w_index,
                                    std::span<const double> counts, std::size_t nboot, const ScoreParams& params,
                                    exec::Executor& executor, std::string* summary = nullptr);

}  // namespace mnemo::analysis::risk

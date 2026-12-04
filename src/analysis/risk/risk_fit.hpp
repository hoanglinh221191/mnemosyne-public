#pragma once

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <string>
#include <string_view>
#include <vector>

#include "analysis/risk/rows_file.hpp"
#include "exec/executor.hpp"
#include "io/json.hpp"

namespace mnemo::analysis::risk {

// Covariates of the risk models, all at the model's w: ln L with L = Lraw + 1/w, ln R2 and ln R.
enum class Term : std::uint8_t { kLnL, kLnR2, kLnR };

[[nodiscard]] std::string_view term_name(Term term) noexcept;  // "lnL", "lnR2", "lnR"

// A model: strata intercepts plus terms. Named as in the lock: "M0" (strata only), "M" followed by terms joined with
// '+', each L, R2 or R: "ML", "MR2", "MR", "ML+R2".
struct ModelSpec {
    std::string name;
    std::vector<Term> terms;
};

// Parses a comma-separated list of model names. Throws std::invalid_argument for a name it cannot read or a term
// given twice.
[[nodiscard]] std::vector<ModelSpec> parse_models(std::string_view list);

// The JSON keys of a w and an age, as the Python of the lock wrote them (str of a float, str of an int): 1.3 ->
// "1.3", 1.0 -> "1.0"; 1000 -> "1000".
[[nodiscard]] std::string weight_key(double w);
[[nodiscard]] std::string age_key(double age);

// Number of strata: 3 dsum + lab with dsum, lab in 0..2.
inline constexpr std::size_t kStrata = 9;

// The rows of the fit domain of one w and one window (R(w) >= rmin), as columns.
struct FitCell {
    std::vector<std::uint8_t> stratum;
    std::vector<std::uint8_t> y;
    std::vector<double> ln_l;
    std::vector<double> ln_r2;
    std::vector<double> ln_r;
    std::uint32_t lraw_min = 0xFFFFFFFFU;
    std::uint32_t lraw_max = 0;
};

struct RowsInput {
    std::filesystem::path path;
    std::string name;    // relative to the inputs' common parent
    std::string sha256;
    std::size_t rows = 0;
};

struct FitData {
    RowsHeader header;                         // of the first file; every file must share its windows and w
    std::vector<RowsInput> inputs;
    std::vector<std::vector<FitCell>> cells;   // [w][window]
    std::size_t rows_total = 0;
    std::size_t mismatched_frames = 0;
    std::size_t tree_rows = 0;
    double tree_worst = 0.0;
};

// Reads the rows files (path and name of each input; in parallel over files, joined in file order), hashes them,
// and keeps, for each w, the rows with R(w) >= rmin. Throws io::FormatError for a damaged file and
// std::invalid_argument when files differ in their windows or w.
[[nodiscard]] FitData load_fit_data(std::vector<RowsInput> inputs, double rmin, exec::Executor& executor);

// The header fields every rows file of one analysis must share: ages, half width, horizon and w. Throws
// std::invalid_argument naming the file that differs.
void check_same_windows(const RowsHeader& first, const RowsHeader& other, const std::string& name);

// Fits every model on every (w, window) cell and returns the coefficient document (docs/analysis.md, "-risk-fit").
// Its "fits" part has the layout of the lock's coef_P1.json, so -risk-score reads either.
[[nodiscard]] io::Json fit_risk_models(const FitData& data, const std::vector<ModelSpec>& models, double rmin,
                                       exec::Executor& executor, std::vector<std::string>* log = nullptr);

}  // namespace mnemo::analysis::risk

#pragma once

#include <filesystem>
#include <string>
#include <utility>
#include <vector>

#include "validate/statistics.hpp"

namespace mnemo::validate {

// A table written both into report.md and as CSV.
class ReportTable {
public:
    explicit ReportTable(std::vector<std::string> header) : header_(std::move(header)) {}

    void row(std::vector<std::string> cells);
    [[nodiscard]] std::string markdown() const;
    void write_csv(const std::filesystem::path& path) const;

private:
    std::vector<std::string> header_;
    std::vector<std::vector<std::string>> rows_;
};

// What one test reports: its part of report.md and the verdicts of its criteria.
struct CheckResult {
    std::string markdown;
    std::vector<std::pair<std::string, Verdict>> verdicts;
};

// Six significant digits, or "nan".
[[nodiscard]] std::string number(double value);
// "[low, high]".
[[nodiscard]] std::string interval_text(const Interval& interval);

}  // namespace mnemo::validate

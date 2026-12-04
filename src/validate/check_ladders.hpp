#pragma once

#include <cstddef>
#include <filesystem>
#include <vector>

#include "validate/cases.hpp"
#include "validate/jobs.hpp"
#include "validate/report.hpp"
#include "validate/statistics.hpp"

namespace mnemo::validate {

// Tests T5 and T6: dilute O motifs forming ladders. At each density the time averages of the ladder counts
// give R_n = <N_n> V^(n-1) / <N_1>^n, which an ideal mixture of ladders makes J_n / 2; a straight-line fit of
// ln R_n against the concentration, extrapolated to zero, is compared with ln(J_n / 2), and its slope measures
// the excluded volume between ladders. The straightness of inner motifs of ladders of 3 and 4 is compared with
// the reference's.
class LadderCheck {
public:
    // Computes the cluster integrals (on `threads` threads).
    LadderCheck(LadderTest test, std::size_t threads, ValidationLog& log);

    [[nodiscard]] std::vector<Job> jobs(const std::filesystem::path& out, ValidationLog& log) const;
    [[nodiscard]] CheckResult analyze(const std::filesystem::path& out, bool with_runs) const;

    // The straightness tables of every density, one unit per replica, read by analyze(); for the contrast of
    // T6 with T5.
    [[nodiscard]] const UnitTable& straightness() const noexcept { return straightness_; }

private:
    LadderTest test_;
    UnitTable reference_;
    mutable UnitTable straightness_{6};
};

// T6 against T5: the mean straightness of inner motifs of 3-ladders, control minus ordered; pass when its
// 95 % interval lies below zero.
[[nodiscard]] CheckResult contrast_control_with_ordered(const UnitTable& control, const UnitTable& ordered);

}  // namespace mnemo::validate

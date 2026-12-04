#pragma once

#include <cstddef>
#include <filesystem>
#include <vector>

#include "validate/cases.hpp"
#include "validate/jobs.hpp"
#include "validate/report.hpp"
#include "validate/statistics.hpp"

namespace mnemo::validate {

// Test T4: two molecules in a box. The fraction of the time their motifs are linked (and, with switching,
// the time in each of the eight states of z_a, z_b and the edge) against the exact canonical ratio
// P(bound) / P(free) = J2 / (V - B) of the reference integrals.
class PairCheck {
public:
    // Computes the reference integrals of every case (on `threads` threads).
    PairCheck(std::vector<PairCase> cases, std::size_t threads, ValidationLog& log);

    [[nodiscard]] std::vector<Job> jobs(const std::filesystem::path& out, ValidationLog& log) const;
    // with_runs false: the references alone.
    [[nodiscard]] CheckResult analyze(const std::filesystem::path& out, bool with_runs) const;

private:
    struct Reference {
        UnitTable dd{2};
        UnitTable mixed{2};
        UnitTable oo{2};
        UnitTable switching{1};  // beta (F_O - F_D) per stage gap
        double ball = 0.0;       // (4 pi / 3) R_link^3
        double volume = 0.0;
    };

    std::vector<PairCase> cases_;
    std::vector<Reference> references_;
};

}  // namespace mnemo::validate

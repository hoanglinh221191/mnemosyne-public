#pragma once

#include <filesystem>
#include <vector>

#include "validate/cases.hpp"
#include "validate/jobs.hpp"
#include "validate/report.hpp"

namespace mnemo::validate {

// The time step in the dense system: each replica melts without stickers from the lattice start, then the
// stickers are switched on (the quench) twice from the same checkpoint, at dt and at dt / 2. Observables of
// the two branches are compared pair by pair: windows after the quench, reaction rates, the restricted mean
// bond lifetime, the MSD from the quench, the mean pressure in each window and the stress relaxation G(t) (its
// value at 0 and its integral to 1 tau0) over the last window. Pass when the 90 % interval of the relative change
// lies within +-5 % (two one-sided tests).
class StepCheck {
public:
    explicit StepCheck(StepTest test) : test_(std::move(test)) {}

    [[nodiscard]] std::vector<Job> jobs(const std::filesystem::path& out, ValidationLog& log) const;
    [[nodiscard]] CheckResult analyze(const std::filesystem::path& out, bool with_runs) const;

private:
    StepTest test_;
};

}  // namespace mnemo::validate

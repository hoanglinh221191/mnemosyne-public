#pragma once

#include <filesystem>
#include <span>
#include <string>
#include <vector>

#include "analysis/endpoint_family.hpp"

namespace mnemo::app {

// One run of -order-endpoints as the tables of rule v3 see it.
struct OperatingView {
    std::string run;  // its directory, as listed
    double dg0 = 0.0;
    analysis::RunGroup group = analysis::RunGroup::kUnclassified;
    bool operating = false;  // a run of -order-operating
    const analysis::FamilyRun* family = nullptr;
    const std::vector<analysis::EndpointOutcome>* outcomes = nullptr;  // by endpoint, as family_table
};

// Rule v3 of the endpoint family (analysis/endpoint_operating.hpp; docs/analysis.md, "Rule v3") over the runs of
// -order-endpoints, with criterion 4 judged on the operating ones. `rows` is family_table over every run, which gives
// criteria 1-3. Writes in `out`:
//   endpoint_operating.csv         per endpoint and dg0 of the operating runs: the counts, (a), (b), d*, the choice
//   endpoint_operating_events.csv  per event on an operating run: what follows its confirmation
//   endpoint_by_dg0.csv            per endpoint, dg0, operating or not, and group: runs and events (criterion 3 by
//                                  dg0, the events of unclassified runs)
// and returns the lines of the summary.
[[nodiscard]] std::vector<std::string> operating_tables(const std::filesystem::path& out,
                                                        std::span<const OperatingView> runs,
                                                        std::span<const analysis::EndpointRow> rows, double bend_cost,
                                                        const analysis::FamilyRule& rule);

}  // namespace mnemo::app

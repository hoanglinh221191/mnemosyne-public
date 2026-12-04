#include "app/order_operating.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <fstream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string_view>
#include <tuple>

#include "analysis/endpoint_operating.hpp"
#include "app/analyze_order.hpp"

namespace mnemo::app {
namespace {

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr std::size_t kNone = static_cast<std::size_t>(-1);

std::ofstream open_table(const std::filesystem::path& path, std::string_view header) {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error(std::format("cannot write {}", path.string()));
    }
    out << header << '\n';
    return out;
}

std::string number(double value) { return std::isnan(value) ? std::string("nan") : std::format("{:.10g}", value); }

std::string signed_dg0(double value) { return std::isnan(value) ? std::string("none") : std::format("{:+.3g}", value); }

bool criteria_1_3(const analysis::EndpointRow& row) noexcept {
    return row.background && row.specificity && row.sensitivity;
}

}  // namespace

std::vector<std::string> operating_tables(const std::filesystem::path& out, std::span<const OperatingView> runs,
                                          std::span<const analysis::EndpointRow> rows, double bend_cost,
                                          const analysis::FamilyRule& rule) {
    const std::span<const std::size_t> sizes(analysis::kFamilySizes);
    const std::span<const double> persists(analysis::kFamilyTimes);

    // The operating runs, with the profile of every event after its confirmation.
    std::vector<const OperatingView*> operating;
    std::vector<std::vector<analysis::EndpointOutcome>> outcomes;
    std::vector<std::vector<analysis::FallProfile>> profiles;
    std::vector<double> dg0;
    for (const OperatingView& view : runs) {
        if (!view.operating) {
            continue;
        }
        const std::size_t stretch =
            std::max<std::size_t>(1, analysis::window_frames(view.family->times, rule.s_window));
        std::vector<analysis::FallProfile> profile;
        for (std::size_t e = 0; e < view.outcomes->size(); ++e) {
            const analysis::EndpointOutcome& outcome = (*view.outcomes)[e];
            analysis::FallProfile none;
            none.stretch = stretch;
            profile.push_back(outcome.event.found ? analysis::fall_profile(*view.family, outcome.event.confirmed,
                                                                           sizes[e / persists.size()], stretch)
                                                  : none);
        }
        operating.push_back(&view);
        outcomes.push_back(*view.outcomes);
        profiles.push_back(std::move(profile));
        dg0.push_back(view.dg0);
    }
    const std::vector<analysis::OperatingRow> table =
        analysis::operating_table(outcomes, profiles, dg0, sizes, persists, rule);
    const std::size_t chosen = analysis::chosen_operating(rows, table);

    std::ofstream cells = open_table(out / "endpoint_operating.csv",
                                     "size,persist,dg0,runs,events,followed,sustained,single,falls_k20,falls_k100,"
                                     "falls_median,a,b,operating,d_star,highest,s_iso_d_star,criteria_1_3,chosen");
    for (std::size_t e = 0; e < table.size(); ++e) {
        const analysis::OperatingRow& row = table[e];
        for (const analysis::OperatingCell& cell : row.cells) {
            cells << std::format("{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}\n", row.size,
                                 number(row.persist), number(cell.dg0), cell.runs, cell.events, cell.followed,
                                 cell.sustained, cell.single, cell.short_falls, cell.long_falls, cell.median_falls,
                                 cell.enough ? 1 : 0, cell.committed ? 1 : 0, cell.operating() ? 1 : 0,
                                 number(row.d_star), number(row.highest),
                                 number(row.has_d_star() ? analysis::isolated_fraction(row.d_star, bend_cost) : kNan),
                                 criteria_1_3(rows[e]) ? 1 : 0, e == chosen ? 1 : 0);
        }
    }
    std::ofstream events = open_table(out / "endpoint_operating_events.csv",
                                      "run,dg0,size,persist,t_order,confirmed,followed,frames_after,below,below_share,"
                                      "longest,stretch,sustained,median_below,final_size");
    for (std::size_t r = 0; r < operating.size(); ++r) {
        for (std::size_t e = 0; e < outcomes[r].size(); ++e) {
            const analysis::EndpointOutcome& outcome = outcomes[r][e];
            if (!outcome.event.found) {
                continue;
            }
            const analysis::FallProfile& p = profiles[r][e];
            events << std::format(
                "{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}\n", csv_field(operating[r]->run), number(dg0[r]),
                sizes[e / persists.size()], number(persists[e % persists.size()]), number(outcome.event.time),
                number(outcome.event.confirmed), outcome.followed ? 1 : 0, p.frames, p.below,
                number(p.frames > 0 ? static_cast<double>(p.below) / static_cast<double>(p.frames) : kNan),
                p.longest, p.stretch, number(p.sustained), p.median_below ? 1 : 0, p.final_size);
        }
    }
    // Runs and events by dg0, operating or not, and group, for every endpoint.
    std::ofstream by_dg0 = open_table(out / "endpoint_by_dg0.csv", "size,persist,dg0,operating,group,runs,events");
    for (std::size_t e = 0; e < rows.size(); ++e) {
        std::map<std::tuple<double, int, int>, std::pair<std::size_t, std::size_t>> counts;
        for (const OperatingView& view : runs) {
            const analysis::EndpointOutcome& outcome = (*view.outcomes)[e];
            if (!analysis::usable(outcome.event)) {
                continue;
            }
            auto& [n, hit] = counts[{view.dg0, view.operating ? 1 : 0, static_cast<int>(view.group)}];
            ++n;
            hit += outcome.event.found ? 1 : 0;
        }
        for (const auto& [key, value] : counts) {
            by_dg0 << std::format("{},{},{},{},{},{},{}\n", rows[e].size, number(rows[e].persist),
                                  number(std::get<0>(key)), std::get<1>(key),
                                  analysis::group_name(static_cast<analysis::RunGroup>(std::get<2>(key))), value.first,
                                  value.second);
        }
    }

    std::vector<std::string> lines;
    std::string values;
    if (!table.empty()) {
        for (const analysis::OperatingCell& cell : table.front().cells) {
            values += (values.empty() ? "" : ", ") + signed_dg0(cell.dg0);
        }
    }
    lines.push_back(std::format("rule v3 on {} operating runs at dg0 {}: per dg0, followed events / runs and sustained "
                                "falls (K frames below L/2 in a row) / followed events",
                                operating.size(), values));
    for (std::size_t e = 0; e < table.size(); ++e) {
        const analysis::OperatingRow& row = table[e];
        std::string text = std::format("  E({:2}, {:4}) 1-3 {}  d* {:>5}  highest {:>5} ", row.size, row.persist,
                                       criteria_1_3(rows[e]) ? "yes" : "no ", signed_dg0(row.d_star),
                                       signed_dg0(row.highest));
        for (const analysis::OperatingCell& cell : row.cells) {
            text += std::format("  {}: {}/{} fell {}/{}{}", signed_dg0(cell.dg0), cell.followed, cell.runs,
                                cell.sustained, cell.followed, cell.operating() ? "" : " x");
        }
        lines.push_back(text + (e == chosen ? "  chosen" : ""));
    }
    if (chosen == kNone) {
        lines.push_back("  rule v3: no endpoint meets criteria 1-3 with a d*: record it, and discuss before any other "
                        "package");
    } else {
        const analysis::OperatingRow& row = table[chosen];
        lines.push_back(std::format("  rule v3 chooses E({}, {:.6g} tau0) with d* = {} (s_iso {:.4g}); it holds at "
                                    "dg0 <= d* only",
                                    row.size, row.persist, signed_dg0(row.d_star),
                                    analysis::isolated_fraction(row.d_star, bend_cost)));
        if (row.size >= 32) {
            lines.push_back("  # L >= 32: discuss before locking (proposal v3, section 2)");
        }
    }
    return lines;
}

}  // namespace mnemo::app

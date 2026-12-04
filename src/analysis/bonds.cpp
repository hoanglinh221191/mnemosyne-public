#include "analysis/bonds.hpp"

#include <algorithm>
#include <format>
#include <limits>
#include <utility>

#include "io/bytes.hpp"

namespace mnemo::analysis {
namespace {

constexpr std::uint64_t key(std::uint32_t a, std::uint32_t b) noexcept {
    return a < b ? (std::uint64_t{a} << 32U) | b : (std::uint64_t{b} << 32U) | a;
}

}  // namespace

BondAnalysis::BondAnalysis(std::size_t motifs, std::vector<std::uint64_t> ages, std::vector<std::uint64_t> lags)
    : state_(stickers::make_sticker_state(motifs)) {
    std::sort(ages.begin(), ages.end());
    ages.erase(std::unique(ages.begin(), ages.end()), ages.end());
    std::sort(lags.begin(), lags.end());
    lags.erase(std::unique(lags.begin(), lags.end()), lags.end());
    for (const std::uint64_t age : ages) {
        const std::size_t index = ages_.size();
        ages_.push_back({age, false, {}, {}, 0});
        points_.push_back({age, index, 0});
        for (const std::uint64_t lag : lags) {
            if (lag > 0 && lag <= std::numeric_limits<std::uint64_t>::max() - age) {
                points_.push_back({age + lag, index, lag});
            }
        }
    }
    std::sort(points_.begin(), points_.end(), [](const Point& left, const Point& right) {
        return left.step != right.step ? left.step < right.step : left.lag < right.lag;
    });
}

void BondAnalysis::graph(std::uint64_t step, const io::GraphSnapshot& snapshot) {
    if (snapshot.z.size() != state_.z.size()) {
        throw io::FormatError("a GRAPH record has another motif count than the topology");
    }
    if (started_) {
        if (io::snapshot_of(state_) != snapshot) {
            throw io::FormatError(std::format("the GRAPH record at step {} differs from the graph the events give",
                                              step));
        }
        return;
    }
    for (const auto& [a, b] : snapshot.edges) {
        if (!state_.graph.can_link(a, b)) {
            throw io::FormatError(std::format("the GRAPH record at step {} gives motif {} or {} a third partner", step,
                                              a, b));
        }
        state_.graph.link(a, b);
        ++initial_;
    }
    state_.z = snapshot.z;
    started_ = true;
}

void BondAnalysis::event(const stickers::ReactionEvent& event) {
    if (!started_) {
        throw io::FormatError("the event log has events before its first GRAPH record");
    }
    evaluate_before(event.step);
    const auto bad = [&event](std::string_view why) {
        return io::FormatError(std::format("event at step {} ({} {} {}) {}", event.step,
                                           stickers::reaction_kind_name(event.kind), event.a, event.b, why));
    };
    if (event.a >= state_.z.size() || (event.b != stickers::kNoMotif && event.b >= state_.z.size())) {
        throw bad("names a motif beyond the topology");
    }
    switch (event.kind) {
    case stickers::ReactionKind::kLink:
        if (!state_.graph.can_link(event.a, event.b)) {
            throw bad("cannot link: the edge exists or a slot is full");
        }
        state_.graph.link(event.a, event.b);
        born_[key(event.a, event.b)] = event.step;
        ++links_;
        break;
    case stickers::ReactionKind::kUnlink: {
        if (!state_.graph.has_edge(event.a, event.b)) {
            throw bad("breaks an edge that is not there");
        }
        const std::uint64_t edge = key(event.a, event.b);
        for (Age& age : ages_) {
            if (!age.taken) {
                continue;
            }
            const auto found = std::lower_bound(age.bonds.begin(), age.bonds.end(), edge);
            if (found != age.bonds.end() && *found == edge) {
                std::uint8_t& broken = age.broken[static_cast<std::size_t>(found - age.bonds.begin())];
                age.broken_count += broken == 0 ? 1 : 0;
                broken = 1;
            }
        }
        if (const auto born = born_.find(edge); born != born_.end()) {
            completed_.push_back(event.step - born->second);
            born_.erase(born);
        }
        state_.graph.unlink(event.a, event.b);
        ++unlinks_;
        break;
    }
    case stickers::ReactionKind::kToO:
    case stickers::ReactionKind::kToD: {
        const std::uint8_t to = event.kind == stickers::ReactionKind::kToO ? 1 : 0;
        if (state_.z[event.a] == to) {
            throw bad("switches a motif to the state it is in");
        }
        state_.z[event.a] = to;
        break;
    }
    }
}

void BondAnalysis::finish(std::uint64_t end_step) {
    if (end_step < std::numeric_limits<std::uint64_t>::max()) {
        evaluate_before(end_step + 1);
    }
    for (const auto& [edge, born] : born_) {
        censored_.push_back(end_step >= born ? end_step - born : 0);
    }
    born_.clear();
}

void BondAnalysis::evaluate_before(std::uint64_t step) {
    while (next_point_ < points_.size() && points_[next_point_].step < step) {
        evaluate(points_[next_point_++]);
    }
}

void BondAnalysis::evaluate(const Point& point) {
    Age& age = ages_[point.age];
    if (point.lag == 0) {
        for (const auto& [a, b] : io::snapshot_of(state_).edges) {
            age.bonds.push_back(key(a, b));
        }
        std::sort(age.bonds.begin(), age.bonds.end());
        age.broken.assign(age.bonds.size(), 0);
        age.taken = true;
        return;
    }
    std::size_t present = 0;
    for (const std::uint64_t edge : age.bonds) {
        present += state_.graph.has_edge(static_cast<std::uint32_t>(edge >> 32U),
                                         static_cast<std::uint32_t>(edge & 0xFFFFFFFFU))
                       ? 1
                       : 0;
    }
    const auto count = static_cast<double>(age.bonds.size());
    const double nan = std::numeric_limits<double>::quiet_NaN();
    memory_.push_back({age.step, point.lag, age.bonds.size(),
                       age.bonds.empty() ? nan : static_cast<double>(age.bonds.size() - age.broken_count) / count,
                       age.bonds.empty() ? nan : static_cast<double>(present) / count});
}

std::vector<BondAnalysis::SurvivalRow> BondAnalysis::survival() const {
    std::vector<std::pair<std::uint64_t, bool>> lifetimes;  // (lifetime, ended)
    lifetimes.reserve(completed_.size() + censored_.size());
    for (const std::uint64_t lifetime : completed_) {
        lifetimes.emplace_back(lifetime, true);
    }
    for (const std::uint64_t lifetime : censored_) {
        lifetimes.emplace_back(lifetime, false);
    }
    std::sort(lifetimes.begin(), lifetimes.end());
    std::vector<SurvivalRow> rows;
    double survival = 1.0;
    std::size_t k = 0;
    while (k < lifetimes.size()) {
        const std::uint64_t lifetime = lifetimes[k].first;
        const std::size_t at_risk = lifetimes.size() - k;
        std::size_t ended = 0;
        while (k < lifetimes.size() && lifetimes[k].first == lifetime) {
            ended += lifetimes[k].second ? 1 : 0;
            ++k;
        }
        if (ended > 0) {
            survival *= 1.0 - static_cast<double>(ended) / static_cast<double>(at_risk);
            rows.push_back({lifetime, at_risk, ended, survival});
        }
    }
    return rows;
}

BondAnalysis::Summary BondAnalysis::summary() const {
    Summary summary;
    summary.initial = initial_;
    summary.completed = completed_.size();
    summary.censored = censored_.size();
    summary.links = links_;
    summary.unlinks = unlinks_;
    double total = 0.0;
    for (const std::uint64_t lifetime : completed_) {
        total += static_cast<double>(lifetime);
    }
    summary.mean_completed = completed_.empty() ? 0.0 : total / static_cast<double>(completed_.size());
    double area = 0.0;
    double survival = 1.0;
    std::uint64_t previous = 0;
    for (const SurvivalRow& row : this->survival()) {
        area += survival * static_cast<double>(row.lifetime - previous);
        survival = row.survival;
        previous = row.lifetime;
    }
    summary.restricted_mean = area;
    return summary;
}

}  // namespace mnemo::analysis

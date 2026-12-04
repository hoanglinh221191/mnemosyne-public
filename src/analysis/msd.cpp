#include "analysis/msd.hpp"

#include <algorithm>
#include <map>
#include <stdexcept>
#include <utility>

namespace mnemo::analysis {

MsdFromOrigins::MsdFromOrigins(const model::Topology& topology, std::vector<std::size_t> origins)
    : topology_(&topology), origins_(std::move(origins)) {
    std::sort(origins_.begin(), origins_.end());
    origins_.erase(std::unique(origins_.begin(), origins_.end()), origins_.end());
}

MsdFromOrigins::Snapshot MsdFromOrigins::snapshot_of(const io::Frame& frame) const {
    const std::size_t beads = topology_->bead_count();
    const std::size_t chains = topology_->chain_count;
    if (frame.beads() != beads) {
        throw std::invalid_argument("a frame does not fit the topology of the MSD");
    }
    Snapshot snapshot{frame.step, frame.time, std::vector<double>(3 * beads), std::vector<double>(3 * chains)};
    for (std::size_t plane = 0; plane < 3; ++plane) {
        double centre = 0.0;
        for (std::size_t i = 0; i < beads; ++i) {
            centre += frame.position(plane, i);
        }
        centre /= static_cast<double>(beads);
        for (std::size_t i = 0; i < beads; ++i) {
            snapshot.beads[3 * i + plane] = frame.position(plane, i) - centre;
        }
        for (std::size_t c = 0; c < chains; ++c) {
            const std::size_t first = topology_->chain_begin[c];
            const std::size_t last = topology_->chain_begin[c + 1];
            double sum = 0.0;
            for (std::size_t i = first; i < last; ++i) {
                sum += snapshot.beads[3 * i + plane];
            }
            snapshot.chains[3 * c + plane] = sum / static_cast<double>(last - first);
        }
    }
    return snapshot;
}

void MsdFromOrigins::add(std::size_t index, const io::Frame& frame) {
    while (next_origin_ < origins_.size() && origins_[next_origin_] < index) {
        ++next_origin_;  // an origin that was never added: skip it
    }
    const bool is_origin = next_origin_ < origins_.size() && origins_[next_origin_] == index;
    if (kept_.empty() && !is_origin) {
        return;
    }
    Snapshot now = snapshot_of(frame);
    const auto squared_mean = [](const std::vector<double>& a, const std::vector<double>& b) {
        double sum = 0.0;
        for (std::size_t k = 0; k < a.size(); ++k) {
            const double d = a[k] - b[k];
            sum += d * d;
        }
        return sum / static_cast<double>(a.size() / 3);
    };
    for (const Snapshot& origin : kept_) {
        rows_.push_back({origin.step, origin.time, now.step, now.time,
                         {squared_mean(now.beads, origin.beads), squared_mean(now.chains, origin.chains)}});
    }
    if (is_origin) {
        kept_.push_back(std::move(now));
        ++next_origin_;
    }
}

std::vector<LagRow> average_by_lag(const std::vector<MsdFromOrigins::Row>& rows) {
    std::map<std::uint64_t, LagRow> by_lag;
    for (const MsdFromOrigins::Row& row : rows) {
        LagRow& sum = by_lag[row.step - row.origin_step];
        sum.lag_steps = row.step - row.origin_step;
        sum.lag_time += row.time - row.origin_time;
        sum.msd.beads += row.msd.beads;
        sum.msd.chains += row.msd.chains;
        ++sum.origins;
    }
    std::vector<LagRow> averaged;
    averaged.reserve(by_lag.size());
    for (auto& [lag, sum] : by_lag) {
        const auto count = static_cast<double>(sum.origins);
        averaged.push_back({lag, sum.lag_time / count, sum.origins, {sum.msd.beads / count, sum.msd.chains / count}});
    }
    return averaged;
}

}  // namespace mnemo::analysis

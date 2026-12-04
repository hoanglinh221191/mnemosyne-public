#include "analysis/overlap.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

#include "analysis/density_profile.hpp"

namespace mnemo::analysis {
namespace {

// Fixed blocks of the pair pass. A step k of a block takes the pairs of beads k and n - 1 - k, n - 1 pairs
// together, so that every step costs the same.
constexpr std::size_t kBlocks = 64;

// x wrapped into [0, length). Rounding can put x - length floor(x / length) at length itself.
double wrapped(double x, double length) noexcept {
    const double w = x - length * std::floor(x / length);
    return w >= length || w < 0.0 ? 0.0 : w;
}

// The minimum image of the difference of two coordinates in [0, length).
inline double image(double d, double length, double half) noexcept {
    d -= d > half ? length : 0.0;
    d += d < -half ? length : 0.0;
    return d;
}

}  // namespace

OverlapFromAges::OverlapFromAges(const model::Topology& topology, std::vector<std::size_t> ages,
                                 std::vector<std::size_t> lags, double threshold, exec::Executor& executor)
    : beads_(topology.bead_count()),
      bonded_next_(topology.bead_count(), 0),
      ages_(std::move(ages)),
      lags_(std::move(lags)),
      threshold_(threshold),
      executor_(&executor) {
    if (!(threshold > 0.0)) {
        throw std::invalid_argument("the overlap needs a positive threshold");
    }
    std::ranges::sort(ages_);
    ages_.erase(std::unique(ages_.begin(), ages_.end()), ages_.end());
    std::ranges::sort(lags_);
    lags_.erase(std::unique(lags_.begin(), lags_.end()), lags_.end());
    std::erase(lags_, std::size_t{0});
    for (std::size_t chain = 0; chain < topology.chain_count; ++chain) {
        for (std::size_t i = topology.chain_begin[chain]; i + 1 < topology.chain_begin[chain + 1]; ++i) {
            bonded_next_[i] = 1;
        }
    }
}

OverlapFromAges::Snapshot OverlapFromAges::snapshot_of(std::size_t index, const io::Frame& frame,
                                                       std::span<const std::uint8_t> windows) const {
    if (frame.beads() != beads_) {
        throw std::invalid_argument("a frame does not fit the topology of the overlap");
    }
    if (!windows.empty() && windows.size() != beads_) {
        throw std::invalid_argument("the windows of a frame do not have the topology's bead count");
    }
    Snapshot snapshot;
    snapshot.index = index;
    snapshot.step = frame.step;
    snapshot.time = frame.time;
    for (std::size_t plane = 0; plane < 3; ++plane) {
        const double length = frame.box[plane];
        snapshot.box[plane] = length;
        std::vector<double>& coordinate = snapshot.position[plane];
        coordinate.resize(beads_);
        for (std::size_t i = 0; i < beads_; ++i) {
            coordinate[i] = wrapped(frame.position(plane, i), length);
        }
    }
    snapshot.dense.assign(beads_, 0);
    for (std::size_t i = 0; i < windows.size(); ++i) {
        snapshot.dense[i] = windows[i] == kDenseWindow ? 1 : 0;
    }
    return snapshot;
}

void OverlapFromAges::add(std::size_t index, const io::Frame& frame, std::span<const std::uint8_t> windows) {
    while (next_age_ < ages_.size() && ages_[next_age_] < index) {
        ++next_age_;  // an age that was never added: skip it
    }
    const bool is_age = next_age_ < ages_.size() && ages_[next_age_] == index;
    const auto due = [&](const Snapshot& origin) { return std::ranges::binary_search(lags_, index - origin.index); };
    if (!is_age && std::ranges::none_of(kept_, due)) {
        return;
    }
    Snapshot now = snapshot_of(index, frame, windows);
    for (const Snapshot& origin : kept_) {
        if (due(origin)) {
            rows_.push_back(compare(origin, now));
        }
    }
    if (is_age) {
        kept_.push_back(std::move(now));
        ++next_age_;
    }
}

void OverlapFromAges::scan(const Snapshot& origin, const Snapshot& now, std::size_t i,
                           Counts& counts) const noexcept {
    const std::array<double, 3> a_box = origin.box;
    const std::array<double, 3> b_box = now.box;
    const std::array<double, 3> a_half{0.5 * a_box[0], 0.5 * a_box[1], 0.5 * a_box[2]};
    const std::array<double, 3> b_half{0.5 * b_box[0], 0.5 * b_box[1], 0.5 * b_box[2]};
    const double* ax = origin.position[0].data();
    const double* ay = origin.position[1].data();
    const double* az = origin.position[2].data();
    const double* bx = now.position[0].data();
    const double* by = now.position[1].data();
    const double* bz = now.position[2].data();
    const std::uint8_t* dense = origin.dense.data();
    const bool dense_i = dense[i] != 0;
    std::uint64_t close = 0;
    std::uint64_t dense_pairs = 0;
    std::uint64_t dense_close = 0;
    double squares = 0.0;
    double dense_squares = 0.0;
    const std::size_t first = i + 1 + bonded_next_[i];
    for (std::size_t j = first; j < beads_; ++j) {
        const double dax = image(ax[i] - ax[j], a_box[0], a_half[0]);
        const double day = image(ay[i] - ay[j], a_box[1], a_half[1]);
        const double daz = image(az[i] - az[j], a_box[2], a_half[2]);
        const double dbx = image(bx[i] - bx[j], b_box[0], b_half[0]);
        const double dby = image(by[i] - by[j], b_box[1], b_half[1]);
        const double dbz = image(bz[i] - bz[j], b_box[2], b_half[2]);
        const double change = std::sqrt(dbx * dbx + dby * dby + dbz * dbz) - std::sqrt(dax * dax + day * day + daz * daz);
        const bool is_close = std::abs(change) < threshold_;
        const bool both_dense = dense_i && dense[j] != 0;
        close += is_close ? 1 : 0;
        squares += change * change;
        dense_pairs += both_dense ? 1 : 0;
        dense_close += both_dense && is_close ? 1 : 0;
        dense_squares += both_dense ? change * change : 0.0;
    }
    counts.pairs += first < beads_ ? beads_ - first : 0;
    counts.close += close;
    counts.squares += squares;
    counts.dense_pairs += dense_pairs;
    counts.dense_close += dense_close;
    counts.dense_squares += dense_squares;
}

OverlapFromAges::Row OverlapFromAges::compare(const Snapshot& origin, const Snapshot& now) {
    const std::size_t n = beads_;
    const std::size_t steps = (n + 1) / 2;
    std::vector<Counts> block_counts(kBlocks);
    executor_->for_blocks(steps, kBlocks, [&](std::size_t first, std::size_t last, std::size_t block) {
        Counts counts;
        for (std::size_t k = first; k < last; ++k) {
            scan(origin, now, k, counts);
            if (n - 1 - k != k) {
                scan(origin, now, n - 1 - k, counts);
            }
        }
        block_counts[block] = counts;
    });
    Counts total;
    for (const Counts& counts : block_counts) {
        total.pairs += counts.pairs;
        total.close += counts.close;
        total.squares += counts.squares;
        total.dense_pairs += counts.dense_pairs;
        total.dense_close += counts.dense_close;
        total.dense_squares += counts.dense_squares;
    }
    Row row;
    row.origin_step = origin.step;
    row.origin_time = origin.time;
    row.step = now.step;
    row.time = now.time;
    row.pairs = total.pairs;
    const auto pairs = static_cast<double>(total.pairs);
    row.overlap = total.pairs > 0 ? static_cast<double>(total.close) / pairs : std::numeric_limits<double>::quiet_NaN();
    row.pair_msd = total.pairs > 0 ? total.squares / pairs : std::numeric_limits<double>::quiet_NaN();
    row.dense_pairs = total.dense_pairs;
    if (total.dense_pairs > 0) {
        const auto dense_pairs = static_cast<double>(total.dense_pairs);
        row.dense_overlap = static_cast<double>(total.dense_close) / dense_pairs;
        row.dense_pair_msd = total.dense_squares / dense_pairs;
    }
    return row;
}

Crossing relaxation_time(std::span<const double> lags, std::span<const double> overlaps) {
    Crossing crossing;
    if (lags.empty() || lags.size() != overlaps.size() ||
        std::ranges::any_of(overlaps, [](double value) { return std::isnan(value); })) {
        return crossing;
    }
    const double target = std::exp(-1.0);
    for (std::size_t k = 0; k < lags.size(); ++k) {
        if (overlaps[k] > target) {
            continue;
        }
        if (k == 0) {
            crossing.status = Crossing::Status::kBeforeFirstLag;
            return crossing;
        }
        const double above = overlaps[k - 1];
        const double below = overlaps[k];
        const double from = std::log(lags[k - 1]);
        const double to = std::log(lags[k]);
        double at = 0.0;
        if (above < 1.0 && below > 0.0) {
            // ln(-ln F) is 0 at F = 1/e.
            const double y_above = std::log(-std::log(above));
            const double y_below = std::log(-std::log(below));
            at = from + (0.0 - y_above) * (to - from) / (y_below - y_above);
        } else {
            at = from + (above - target) * (to - from) / (above - below);
        }
        crossing.tau = std::exp(at);
        crossing.status = Crossing::Status::kFound;
        return crossing;
    }
    crossing.status = Crossing::Status::kBeyondLastLag;
    return crossing;
}

const char* status_name(Crossing::Status status) noexcept {
    switch (status) {
    case Crossing::Status::kFound:
        return "found";
    case Crossing::Status::kBeyondLastLag:
        return "beyond_last_lag";
    case Crossing::Status::kBeforeFirstLag:
        return "before_first_lag";
    case Crossing::Status::kNoData:
        break;
    }
    return "no_data";
}

}  // namespace mnemo::analysis

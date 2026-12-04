#include "analysis/density_profile.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>
#include <stdexcept>

namespace mnemo::analysis {
namespace {

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr double kFitLevel = 0.8;  // |y| below which a bin counts as interface in the tanh fit
constexpr double kContrast = 2.0;  // a slab needs a dense window this many times denser than the dilute one

bool has_slab(double dense, double dilute) noexcept { return dense > kContrast * dilute && dense > 0.0; }

// z wrapped into [0, length). Rounding can put z - length floor(z / length) at length itself, and a z just
// below 0 there too; both are 0.
double wrap(double z, double length) noexcept {
    const double wrapped = z - length * std::floor(z / length);
    return wrapped >= length || wrapped < 0.0 ? 0.0 : wrapped;
}

}  // namespace

SlabCentre circular_centre(const io::Frame& frame) {
    const double lz = frame.box[2];
    const std::size_t beads = frame.beads();
    if (beads == 0 || !(lz > 0.0)) {
        throw std::invalid_argument("the slab centre needs beads and a box");
    }
    const double to_angle = 2.0 * std::numbers::pi / lz;
    double cosines = 0.0;
    double sines = 0.0;
    for (std::size_t bead = 0; bead < beads; ++bead) {
        const double angle = to_angle * wrap(frame.position(2, bead), lz);
        cosines += std::cos(angle);
        sines += std::sin(angle);
    }
    return {wrap(std::atan2(sines, cosines) / to_angle, lz),
            std::hypot(cosines, sines) / static_cast<double>(beads)};
}

DensityProfile::DensityProfile(const model::Topology& topology, const DensityProfileOptions& options)
    : topology_(&topology), options_(options), sticker_(topology.bead_count(), 0) {
    if (!(options.bin_width > 0.0) || !(options.dense_window >= 0.0) || !(options.dilute_window >= 0.0)) {
        throw std::invalid_argument("the density profile needs a positive bin width and non-negative windows");
    }
    for (const std::uint32_t bead : topology.motif_sticker) {
        sticker_[bead] = 1;
    }
}

void DensityProfile::set_up(const io::Frame& frame) {
    box_ = {frame.box[0], frame.box[1], frame.box[2]};
    const double lz = box_[2];
    if (!(box_[0] > 0.0) || !(box_[1] > 0.0) || !(lz > 0.0)) {
        throw std::invalid_argument("a frame without a box has no density profile");
    }
    bins_ = std::max<std::size_t>(1, static_cast<std::size_t>(std::llround(lz / options_.bin_width)));
    dense_window_ = options_.dense_window > 0.0 ? options_.dense_window : lz / 6.0;
    dilute_window_ = options_.dilute_window > 0.0 ? options_.dilute_window : lz / 6.0;
    if (dense_window_ + dilute_window_ > lz) {
        throw std::invalid_argument(std::format("the dense window ({:.4g}) and the dilute window ({:.4g}) overlap in a "
                                                "box of lz = {:.4g}",
                                                dense_window_, dilute_window_, lz));
    }
    counts_.assign(bins_, Densities{});
}

double DensityProfile::thickness(double dense, double dilute) const noexcept {
    if (!has_slab(dense, dilute)) {
        return kNan;
    }
    const double per_area = static_cast<double>(topology_->bead_count()) / (box_[0] * box_[1]);
    return (per_area - dilute * box_[2]) / (dense - dilute);
}

PhaseRow DensityProfile::add(const io::Frame& frame, bool average, std::vector<std::uint8_t>* windows) {
    const std::size_t beads = topology_->bead_count();
    if (frame.beads() != beads) {
        throw std::invalid_argument("a frame does not fit the topology of the density profile");
    }
    if (bins_ == 0) {
        set_up(frame);
    } else if (frame.box[0] != box_[0] || frame.box[1] != box_[1] || frame.box[2] != box_[2]) {
        throw std::invalid_argument("the density profile needs one box, and a frame has another");
    }
    const std::size_t motifs = topology_->motif_count();
    if (frame.has_graph && frame.graph.z.size() != motifs) {
        throw std::invalid_argument("a frame's graph does not have the topology's motif count");
    }

    PhaseRow row;
    row.step = frame.step;
    row.time = frame.time;
    row.centre = circular_centre(frame);
    const double lz = box_[2];
    const double width = lz / static_cast<double>(bins_);
    const double dense_reach = 0.5 * dense_window_;
    const double dilute_reach = 0.5 * (lz - dilute_window_);
    std::array<Densities, 2> in_window{};
    const auto count = [](Densities& counts, bool sticker, bool ordered) {
        counts.beads += 1.0;
        counts.stickers += sticker ? 1.0 : 0.0;
        counts.o_stickers += ordered ? 1.0 : 0.0;
    };
    if (windows != nullptr) {
        windows->assign(beads, kOutsideWindows);
    }
    for (std::size_t bead = 0; bead < beads; ++bead) {
        const double shifted = wrap(frame.position(2, bead) - row.centre.z + 0.5 * lz, lz);
        const bool sticker = sticker_[bead] != 0;
        const std::int32_t motif = topology_->bead_motif[bead];
        const bool ordered = sticker && frame.has_graph && frame.graph.z[static_cast<std::size_t>(motif)] != 0;
        const double from_centre = std::abs(shifted - 0.5 * lz);
        if (from_centre < dense_reach) {
            count(in_window[0], sticker, ordered);
            if (windows != nullptr) {
                (*windows)[bead] = kDenseWindow;
            }
        } else if (from_centre > dilute_reach) {
            count(in_window[1], sticker, ordered);
            if (windows != nullptr) {
                (*windows)[bead] = kDiluteWindow;
            }
        }
        if (average) {
            const auto bin = std::min(bins_ - 1, static_cast<std::size_t>(shifted / width));
            count(counts_[bin], sticker, ordered);
        }
    }

    const auto density = [this](const Densities& counts, double window, double frames) {
        const double volume = box_[0] * box_[1] * window * frames;
        return Densities{counts.beads / volume, counts.stickers / volume, counts.o_stickers / volume};
    };
    row.dense = density(in_window[0], dense_window_, 1.0);
    row.dilute = density(in_window[1], dilute_window_, 1.0);
    row.thickness = thickness(row.dense.beads, row.dilute.beads);
    if (average) {
        for (std::size_t k = 0; k < 2; ++k) {
            window_counts_[k].beads += in_window[k].beads;
            window_counts_[k].stickers += in_window[k].stickers;
            window_counts_[k].o_stickers += in_window[k].o_stickers;
        }
        ++averaged_frames_;
        last_ = row;
    }
    return row;
}

std::vector<ProfileBin> DensityProfile::averaged() const {
    std::vector<ProfileBin> bins;
    if (averaged_frames_ == 0) {
        return bins;
    }
    const double width = box_[2] / static_cast<double>(bins_);
    const double volume = box_[0] * box_[1] * width * static_cast<double>(averaged_frames_);
    bins.reserve(bins_);
    for (std::size_t k = 0; k < bins_; ++k) {
        const Densities& counts = counts_[k];
        bins.push_back({(static_cast<double>(k) + 0.5) * width - 0.5 * box_[2],
                        {counts.beads / volume, counts.stickers / volume, counts.o_stickers / volume}});
    }
    return bins;
}

PhaseRow DensityProfile::averaged_phases() const {
    PhaseRow row = last_;
    if (averaged_frames_ == 0) {
        return row;
    }
    const auto frames = static_cast<double>(averaged_frames_);
    const auto density = [&](const Densities& counts, double window) {
        const double volume = box_[0] * box_[1] * window * frames;
        return Densities{counts.beads / volume, counts.stickers / volume, counts.o_stickers / volume};
    };
    row.dense = density(window_counts_[0], dense_window_);
    row.dilute = density(window_counts_[1], dilute_window_);
    row.thickness = thickness(row.dense.beads, row.dilute.beads);
    return row;
}

InterfaceFit DensityProfile::fit() const {
    InterfaceFit result;
    const PhaseRow phases = averaged_phases();
    const double dense = phases.dense.beads;
    const double dilute = phases.dilute.beads;
    if (averaged_frames_ == 0 || !has_slab(dense, dilute)) {
        return result;
    }
    double sum_u = 0.0;
    double sum_v = 0.0;
    double sum_uu = 0.0;
    double sum_uv = 0.0;
    for (const ProfileBin& bin : averaged()) {
        const double y = (2.0 * bin.density.beads - dense - dilute) / (dense - dilute);
        if (std::abs(y) < kFitLevel) {
            const double u = std::abs(bin.z);
            const double v = std::atanh(-y);
            sum_u += u;
            sum_v += v;
            sum_uu += u * u;
            sum_uv += u * v;
            ++result.bins;
        }
    }
    if (result.bins < 3) {
        return result;
    }
    const auto n = static_cast<double>(result.bins);
    const double spread = n * sum_uu - sum_u * sum_u;
    const double slope = spread > 0.0 ? (n * sum_uv - sum_u * sum_v) / spread : kNan;
    if (!(slope > 0.0)) {
        return result;
    }
    const double intercept = (sum_v - slope * sum_u) / n;
    const double width = 1.0 / slope;
    const double position = -intercept / slope;
    // A tanh profile has its midpoint on the equimolar surface. A fit far from it describes a profile of
    // another shape, such as the layers of the slab start's lattice, whose bins alternate between full and
    // nearly empty.
    const double bin = box_[2] / static_cast<double>(bins_);
    if (!(std::abs(position - 0.5 * phases.thickness) <= std::max(width, bin))) {
        return result;
    }
    result.width = width;
    result.position = position;
    return result;
}

}  // namespace mnemo::analysis

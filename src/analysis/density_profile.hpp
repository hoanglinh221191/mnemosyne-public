#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include "io/frame_codec.hpp"
#include "model/topology.hpp"

namespace mnemo::analysis {

// Where a slab sits along z, by the circular mean (Bai and Breen 2008): each bead's z becomes the angle
// 2 pi z / lz, the unit vectors of these angles are averaged, and the angle of the mean maps back to a z in
// [0, lz). Unlike a plain mean it does not depend on where the periodic boundary cuts the slab, and beads
// spread evenly over the box (the dilute phase) add nothing to it on average. `resultant` is the length of
// the mean vector: near 0 when the beads fill the box evenly, sin(pi w / lz) / (pi w / lz) for a uniform
// slab of thickness w (0.83 at w = lz / 3) and 1 for a plane. Near 0 the centre is noise: there is no slab.
struct SlabCentre {
    double z = 0.0;
    double resultant = 0.0;
};

[[nodiscard]] SlabCentre circular_centre(const io::Frame& frame);

// The bins and windows of the density profile along z, in sigma. A window of 0 means lz / 6.
struct DensityProfileOptions {
    double bin_width = 0.5;      // lz is cut into round(lz / bin_width) bins of equal width
    double dense_window = 0.0;   // centred on the slab
    double dilute_window = 0.0;  // centred on the plane farthest from the slab
};

// Number densities (sigma^-3) of the beads, of the sticker beads (one per motif) and of the sticker beads of
// O motifs.
struct Densities {
    double beads = 0.0;
    double stickers = 0.0;
    double o_stickers = 0.0;
};

// One frame, or the frames averaged: the slab centre, the densities in the dense and dilute windows, and
// the thickness of the equimolar (Gibbs) slab, the slab of sharp edges at those two densities that holds
// every bead: (N / (lx ly) - rho_dilute lz) / (rho_dense - rho_dilute). Without a slab the windows differ
// only by noise and so would the thickness: it is NaN unless rho_dense > 2 rho_dilute.
struct PhaseRow {
    std::uint64_t step = 0;
    double time = 0.0;
    SlabCentre centre;
    Densities dense;
    Densities dilute;
    double thickness = std::numeric_limits<double>::quiet_NaN();
};

// One bin of the averaged profile: z of its middle measured from the slab centre, in [-lz / 2, lz / 2].
struct ProfileBin {
    double z = 0.0;
    Densities density;
};

// rho(u) = (rho_d + rho_v) / 2 - (rho_d - rho_v) / 2 tanh((u - position) / width) fitted to the averaged bead
// profile folded about the centre (u = |z|), with rho_d and rho_v the averaged window densities. With those
// fixed the fit is linear, atanh(-y) = (u - position) / width for y = (2 rho - rho_d - rho_v) / (rho_d -
// rho_v), and it uses the bins with |y| < 0.8: the interfaces, not the noise of the plateaus. The 10-90
// width of the interface is 2 atanh(0.8) width = 2.197 width. NaN without a slab (rho_d > 2 rho_v, as for the
// thickness), when fewer than 3 bins qualify, and when the midpoint lies farther than max(width, bin width)
// from the equimolar surface, where a tanh profile has it: the profile then has another shape.
struct InterfaceFit {
    double position = std::numeric_limits<double>::quiet_NaN();
    double width = std::numeric_limits<double>::quiet_NaN();
    std::size_t bins = 0;
};

// A bead's place in one frame of the profile (DensityProfile::add).
constexpr std::uint8_t kOutsideWindows = 0;
constexpr std::uint8_t kDenseWindow = 1;
constexpr std::uint8_t kDiluteWindow = 2;

// The density profile along z (plan v02, section 7, "geometry"). In each frame z is shifted so that the
// slab's centre (circular_centre) sits at lz / 2, and wrapped into [0, lz); the frame then gives its phase
// densities, the means over the dense window, centred there, and over the dilute window, which runs through
// the periodic boundary, as far from the slab as the box allows. Frames added with `average` also enter the
// averaged profile. Every frame must have the box of the first one.
class DensityProfile {
public:
    DensityProfile(const model::Topology& topology, const DensityProfileOptions& options);

    // `windows`, when given, receives each bead's window in this frame: kDenseWindow, kDiluteWindow or
    // kOutsideWindows.
    PhaseRow add(const io::Frame& frame, bool average, std::vector<std::uint8_t>* windows = nullptr);

    [[nodiscard]] std::size_t averaged_frames() const noexcept { return averaged_frames_; }
    // Empty before a frame was averaged.
    [[nodiscard]] std::vector<ProfileBin> averaged() const;
    // The window densities over the averaged frames (step, time and centre are those of the last one).
    [[nodiscard]] PhaseRow averaged_phases() const;
    [[nodiscard]] InterfaceFit fit() const;
    // The window widths in use, known after the first frame.
    [[nodiscard]] double dense_window() const noexcept { return dense_window_; }
    [[nodiscard]] double dilute_window() const noexcept { return dilute_window_; }

private:
    void set_up(const io::Frame& frame);
    [[nodiscard]] double thickness(double dense, double dilute) const noexcept;

    const model::Topology* topology_;
    DensityProfileOptions options_;
    std::vector<std::uint8_t> sticker_;  // per bead: 1 when it is the sticker of a motif
    std::array<double, 3> box_{};
    std::size_t bins_ = 0;
    double dense_window_ = 0.0;
    double dilute_window_ = 0.0;
    std::vector<Densities> counts_;          // per bin, summed over the averaged frames
    std::array<Densities, 2> window_counts_{};  // dense, dilute, summed over the averaged frames
    std::size_t averaged_frames_ = 0;
    PhaseRow last_{};
};

}  // namespace mnemo::analysis

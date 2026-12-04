#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <string_view>

#include "core/state.hpp"
#include "io/frame_codec.hpp"
#include "model/topology.hpp"

namespace mnemo::test {

// max(worst, value) that keeps a NaN. std::max drops a NaN (every comparison with it is false), so a
// worst-case tracked with it would let a NaN force or energy pass a later CHECK(worst < tolerance).
[[nodiscard]] inline double worst_of(double worst, double value) noexcept {
    if (std::isnan(worst) || std::isnan(value)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return std::max(worst, value);
}

// Chains grown as random walks inside a sphere of `radius` at the centre of a cubic box of edge
// `box_edge`: bonds of 0.95-1.05 sigma, successive bonds at most about 107 degrees apart, and no two
// beads closer than 0.9 sigma unless bonded. Velocities and forces are zero.
[[nodiscard]] core::State random_walk_state(const model::Topology& topology, double box_edge, double radius,
                                            std::uint64_t seed);

// Component `axis` (0, 1, 2 = x, y, z) of a bead's position or force.
[[nodiscard]] double& coordinate(core::State& state, std::size_t bead, int axis) noexcept;
[[nodiscard]] double force(const core::State& state, std::size_t bead, int axis) noexcept;

// A cutoff in [lo, hi] as far as it can be from every pair distance of the state (minimum image), and that
// distance. Where a pair force jumps at its cutoff, a finite difference across it measures the jump, so a test
// that moves beads by h needs a gap well above h.
struct ClearCutoff {
    double cutoff = 0.0;
    double gap = 0.0;
};
[[nodiscard]] ClearCutoff cutoff_clear_of_pairs(const core::State& state, double lo, double hi);

// A frame at `step` (time 0.005 step) in a cube of 20 sigma, every bead at the origin on a grid of 1e-3 sigma.
[[nodiscard]] io::Frame empty_frame(const model::Topology& topology, std::uint64_t step);

// Puts a bead of a frame made by empty_frame at (x, y, z), to the nearest grid point.
void place(io::Frame& frame, std::size_t bead, double x, double y, double z);

// A motif's sticker at (x, y, 0), and its first and last beads at z = -1 and z = +1: direction +z.
void place_motif(io::Frame& frame, const model::Topology& topology, std::uint32_t motif, double x, double y);

// A new directory under the system's temporary directory, removed with its contents at destruction.
class TempDir {
public:
    explicit TempDir(std::string_view name);
    ~TempDir();
    TempDir(const TempDir&) = delete;
    TempDir& operator=(const TempDir&) = delete;

    [[nodiscard]] const std::filesystem::path& path() const noexcept { return path_; }

private:
    std::filesystem::path path_;
};

// Damages one byte of a file in place (xor 0x5A), as a bad disk block would.
void flip_byte(const std::filesystem::path& path, std::uint64_t offset);

}  // namespace mnemo::test

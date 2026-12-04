#pragma once

#include <cstddef>

#include "core/aligned_vector.hpp"
#include "core/box.hpp"

namespace mnemo::core {

// Per-bead arrays in structure-of-arrays layout. Positions are unwrapped (see Box).
struct State {
    Box box{};
    AlignedVector<double> x;
    AlignedVector<double> y;
    AlignedVector<double> z;
    AlignedVector<double> vx;
    AlignedVector<double> vy;
    AlignedVector<double> vz;
    AlignedVector<double> fx;
    AlignedVector<double> fy;
    AlignedVector<double> fz;

    [[nodiscard]] std::size_t size() const noexcept { return x.size(); }

    // Sets the bead count of every array; new entries are zero.
    void resize(std::size_t beads);
    void zero_forces() noexcept;
};

}  // namespace mnemo::core

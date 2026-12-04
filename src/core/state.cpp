#include "core/state.hpp"

#include <algorithm>
#include <initializer_list>

namespace mnemo::core {

void State::resize(std::size_t beads) {
    for (AlignedVector<double>* array : {&x, &y, &z, &vx, &vy, &vz, &fx, &fy, &fz}) {
        array->resize(beads, 0.0);
    }
}

void State::zero_forces() noexcept {
    std::fill(fx.begin(), fx.end(), 0.0);
    std::fill(fy.begin(), fy.end(), 0.0);
    std::fill(fz.begin(), fz.end(), 0.0);
}

}  // namespace mnemo::core

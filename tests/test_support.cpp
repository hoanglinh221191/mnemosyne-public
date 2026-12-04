#include "test_support.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <format>
#include <fstream>
#include <numbers>
#include <stdexcept>
#include <system_error>
#include <vector>

#include "rng/pcg32.hpp"

namespace mnemo::test {
namespace {

using Vec = std::array<double, 3>;

Vec random_unit_vector(rng::Pcg32& random) {
    const double cos_theta = 2.0 * random.next_unit() - 1.0;
    const double phi = 2.0 * std::numbers::pi * random.next_unit();
    const double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));
    return {sin_theta * std::cos(phi), sin_theta * std::sin(phi), cos_theta};
}

Vec position(const core::State& state, std::size_t bead) { return {state.x[bead], state.y[bead], state.z[bead]}; }

double distance2(const Vec& a, const Vec& b) {
    const double dx = a[0] - b[0];
    const double dy = a[1] - b[1];
    const double dz = a[2] - b[2];
    return dx * dx + dy * dy + dz * dz;
}

}  // namespace

core::State random_walk_state(const model::Topology& topology, double box_edge, double radius, std::uint64_t seed) {
    core::State state;
    state.box = core::Box::cubic(box_edge);
    state.resize(topology.bead_count());
    rng::Pcg32 random(seed, 0x72616e646f6d7721ULL);
    const Vec centre{0.5 * box_edge, 0.5 * box_edge, 0.5 * box_edge};

    for (std::size_t chain = 0; chain < topology.chain_count; ++chain) {
        const std::size_t first = topology.chain_begin[chain];
        const std::size_t last = topology.chain_begin[chain + 1];
        for (std::size_t bead = first; bead < last; ++bead) {
            bool placed = false;
            for (int attempt = 0; attempt < 200000 && !placed; ++attempt) {
                const Vec u = random_unit_vector(random);
                Vec candidate{};
                if (bead == first) {
                    const double r = radius * std::cbrt(random.next_unit());
                    candidate = {centre[0] + r * u[0], centre[1] + r * u[1], centre[2] + r * u[2]};
                } else {
                    if (bead >= first + 2) {
                        const Vec previous = position(state, bead - 1);
                        const Vec before = position(state, bead - 2);
                        const Vec bond{previous[0] - before[0], previous[1] - before[1], previous[2] - before[2]};
                        const double length = std::sqrt(bond[0] * bond[0] + bond[1] * bond[1] + bond[2] * bond[2]);
                        if ((u[0] * bond[0] + u[1] * bond[1] + u[2] * bond[2]) / length < -0.3) {
                            continue;
                        }
                    }
                    const double length = 0.95 + 0.1 * random.next_unit();
                    const Vec previous = position(state, bead - 1);
                    candidate = {previous[0] + length * u[0], previous[1] + length * u[1], previous[2] + length * u[2]};
                    if (distance2(candidate, centre) > radius * radius) {
                        continue;
                    }
                }
                bool clear = true;
                for (std::size_t other = 0; other < bead && clear; ++other) {
                    if (bead != first && other == bead - 1) {
                        continue;
                    }
                    clear = distance2(candidate, position(state, other)) >= 0.81;
                }
                if (clear) {
                    state.x[bead] = candidate[0];
                    state.y[bead] = candidate[1];
                    state.z[bead] = candidate[2];
                    placed = true;
                }
            }
            if (!placed) {
                throw std::runtime_error("random_walk_state: no room for another bead; use a larger radius");
            }
        }
    }
    return state;
}

double& coordinate(core::State& state, std::size_t bead, int axis) noexcept {
    return axis == 0 ? state.x[bead] : axis == 1 ? state.y[bead] : state.z[bead];
}

double force(const core::State& state, std::size_t bead, int axis) noexcept {
    return axis == 0 ? state.fx[bead] : axis == 1 ? state.fy[bead] : state.fz[bead];
}

ClearCutoff cutoff_clear_of_pairs(const core::State& state, double lo, double hi) {
    // The pair distances near [lo, hi], with sentinels one interval-width beyond each end, so that every gap
    // between neighbours in the sorted list has two sides.
    const double margin = hi - lo;
    std::vector<double> distances{lo - margin, hi + margin};
    const core::Box& box = state.box;
    for (std::size_t i = 0; i < state.size(); ++i) {
        for (std::size_t j = i + 1; j < state.size(); ++j) {
            const double dx = core::minimum_image(state.x[i] - state.x[j], box.lx, box.inv_lx);
            const double dy = core::minimum_image(state.y[i] - state.y[j], box.ly, box.inv_ly);
            const double dz = core::minimum_image(state.z[i] - state.z[j], box.lz, box.inv_lz);
            const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
            if (r > lo - margin && r < hi + margin) {
                distances.push_back(r);
            }
        }
    }
    std::ranges::sort(distances);
    ClearCutoff best{lo, -1.0};
    for (std::size_t k = 0; k + 1 < distances.size(); ++k) {
        const double below = distances[k];
        const double above = distances[k + 1];
        if (above < lo || below > hi) {
            continue;
        }
        const double cutoff = std::clamp(0.5 * (below + above), lo, hi);
        const double gap = std::min(cutoff - below, above - cutoff);
        if (gap > best.gap) {
            best = {cutoff, gap};
        }
    }
    return best;
}

io::Frame empty_frame(const model::Topology& topology, std::uint64_t step) {
    io::Frame frame;
    frame.step = step;
    frame.time = 0.005 * static_cast<double>(step);
    frame.box = {20.0, 20.0, 20.0, 0.0, 0.0, 0.0};
    frame.quantum = 1e-3;
    frame.grid.assign(3 * topology.bead_count(), 0);
    return frame;
}

void place(io::Frame& frame, std::size_t bead, double x, double y, double z) {
    const std::size_t beads = frame.beads();
    frame.grid[bead] = static_cast<std::int32_t>(std::llround(x / frame.quantum));
    frame.grid[beads + bead] = static_cast<std::int32_t>(std::llround(y / frame.quantum));
    frame.grid[2 * beads + bead] = static_cast<std::int32_t>(std::llround(z / frame.quantum));
}

void place_motif(io::Frame& frame, const model::Topology& topology, std::uint32_t motif, double x, double y) {
    place(frame, topology.motif_sticker[motif], x, y, 0.0);
    place(frame, topology.motif_first[motif], x, y, -1.0);
    place(frame, topology.motif_last[motif], x, y, 1.0);
}

TempDir::TempDir(std::string_view name) {
    static unsigned made = 0;
    const auto ticks = std::chrono::steady_clock::now().time_since_epoch().count();
    path_ = std::filesystem::temp_directory_path() / std::format("mnemo_test_{}_{}_{}", name, ticks, made++);
    std::filesystem::create_directories(path_);
}

TempDir::~TempDir() {
    std::error_code ignored;
    std::filesystem::remove_all(path_, ignored);
}

void flip_byte(const std::filesystem::path& path, std::uint64_t offset) {
    std::fstream file(path, std::ios::in | std::ios::out | std::ios::binary);
    file.seekg(static_cast<std::streamoff>(offset));
    char byte = 0;
    file.read(&byte, 1);
    byte = static_cast<char>(byte ^ 0x5A);
    file.seekp(static_cast<std::streamoff>(offset));
    file.write(&byte, 1);
    if (!file) {
        throw std::runtime_error(std::format("cannot change byte {} of {}", offset, path.string()));
    }
}

}  // namespace mnemo::test

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

#include "core/state.hpp"
#include "io/bytes.hpp"
#include "io/graph_codec.hpp"
#include "model/topology.hpp"
#include "stickers/graph.hpp"

namespace mnemo::io {

struct FrameOptions {
    double quantum = 1e-3;  // q, sigma
    bool velocities = false;
    double velocity_quantum = 1e-3;  // sigma / tau0
};

// FRAME payload:
//   u64 step, f64 time, f64 box[6] (lx, ly, lz, then three tilts that stay 0 until shear is added),
//   u32 beads, u32 chains, u32 contents (bit 0: graph, bit 1: velocities), f64 q,
//   packed zigzag(Q) of each chain's first bead, then packed zigzag(Q_i - Q_(i-1)) of every other bead along
//   its chain, with Q = round(x / q), plane x, then y, then z;
//   the graph (graph_codec.hpp) when present;
//   the velocities when present: f64 quantum, packed zigzag(round(v / quantum)), planes x, y, z.
// Decoding sums integers along each chain, so it returns Q exactly: no error builds up along a chain.
// Throws std::domain_error when a coordinate or velocity lies beyond the grid (|value / quantum| >= 2^31).
[[nodiscard]] Bytes encode_frame(const model::Topology& topology, const core::State& state,
                                 const stickers::StickerState* stickers, std::uint64_t step, double time,
                                 const FrameOptions& options);

struct Frame {
    std::uint64_t step = 0;
    double time = 0.0;
    std::array<double, 6> box{};
    double quantum = 0.0;
    std::vector<std::int32_t> grid;  // round(x / q): plane x for every bead, then y, then z
    bool has_graph = false;
    GraphSnapshot graph;
    bool has_velocities = false;
    double velocity_quantum = 0.0;
    std::vector<std::int32_t> velocity_grid;

    [[nodiscard]] std::size_t beads() const noexcept { return grid.size() / 3; }
    [[nodiscard]] double position(std::size_t plane, std::size_t bead) const noexcept {
        return quantum * static_cast<double>(grid[plane * beads() + bead]);
    }
    [[nodiscard]] double velocity(std::size_t plane, std::size_t bead) const noexcept {
        return velocity_quantum * static_cast<double>(velocity_grid[plane * beads() + bead]);
    }
};

// Throws FormatError when the payload does not fit the topology or is damaged.
[[nodiscard]] Frame decode_frame(std::span<const std::uint8_t> payload, const model::Topology& topology);

}  // namespace mnemo::io

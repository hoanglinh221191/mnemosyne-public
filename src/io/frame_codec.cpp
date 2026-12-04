#include "io/frame_codec.hpp"

#include <cmath>
#include <format>
#include <stdexcept>
#include <string_view>
#include <utility>

#include "io/bitpack.hpp"

namespace mnemo::io {
namespace {

constexpr std::uint32_t kHasGraph = 1;
constexpr std::uint32_t kHasVelocities = 2;
constexpr std::string_view kAxes = "xyz";

std::int32_t to_grid(double value, double quantum, std::string_view what, std::size_t bead) {
    const double scaled = value / quantum;
    if (!(std::abs(scaled) < 2147483647.0)) {
        throw std::domain_error(std::format("{} of bead {} is {:.6g}, beyond the frame grid of {:.3g} (2^31 steps)",
                                            what, bead, value, quantum));
    }
    return static_cast<std::int32_t>(std::llround(scaled));
}

std::uint32_t step_along_chain(std::int32_t later, std::int32_t earlier, std::size_t bead) {
    const std::int64_t difference = std::int64_t{later} - earlier;
    if (!std::in_range<std::int32_t>(difference)) {
        throw std::domain_error(std::format("bead {} is too far from the bead before it for the frame grid", bead));
    }
    return zigzag(static_cast<std::int32_t>(difference));
}

}  // namespace

Bytes encode_frame(const model::Topology& topology, const core::State& state, const stickers::StickerState* stickers,
                   std::uint64_t step, double time, const FrameOptions& options) {
    const std::size_t beads = state.size();
    const std::size_t chains = topology.chain_count;
    if (beads != topology.bead_count()) {
        throw std::invalid_argument("a frame's state and topology disagree on the bead count");
    }
    Bytes out;
    ByteWriter writer(out);
    writer.put(step);
    writer.put(time);
    for (const double value : {state.box.lx, state.box.ly, state.box.lz, 0.0, 0.0, 0.0}) {
        writer.put(value);
    }
    writer.put(checked_cast<std::uint32_t>(beads, "the bead count"));
    writer.put(checked_cast<std::uint32_t>(chains, "the chain count"));
    writer.put((stickers != nullptr ? kHasGraph : 0U) | (options.velocities ? kHasVelocities : 0U));
    writer.put(options.quantum);

    const core::AlignedVector<double>* positions[] = {&state.x, &state.y, &state.z};
    std::vector<std::int32_t> grid(beads);
    std::vector<std::uint32_t> heads;
    std::vector<std::uint32_t> bonds;
    heads.reserve(3 * chains);
    bonds.reserve(3 * (beads - chains));
    for (std::size_t plane = 0; plane < 3; ++plane) {
        const std::string what = std::format("position {}", kAxes[plane]);
        for (std::size_t i = 0; i < beads; ++i) {
            grid[i] = to_grid((*positions[plane])[i], options.quantum, what, i);
        }
        for (std::size_t c = 0; c < chains; ++c) {
            heads.push_back(zigzag(grid[topology.chain_begin[c]]));
            for (std::size_t i = topology.chain_begin[c] + 1; i < topology.chain_begin[c + 1]; ++i) {
                bonds.push_back(step_along_chain(grid[i], grid[i - 1], i));
            }
        }
    }
    pack(heads, out);
    pack(bonds, out);

    if (stickers != nullptr) {
        encode_graph(snapshot_of(*stickers), out);
    }
    if (options.velocities) {
        writer.put(options.velocity_quantum);
        const core::AlignedVector<double>* velocities[] = {&state.vx, &state.vy, &state.vz};
        std::vector<std::uint32_t> packed;
        packed.reserve(3 * beads);
        for (std::size_t plane = 0; plane < 3; ++plane) {
            const std::string what = std::format("velocity {}", kAxes[plane]);
            for (std::size_t i = 0; i < beads; ++i) {
                packed.push_back(zigzag(to_grid((*velocities[plane])[i], options.velocity_quantum, what, i)));
            }
        }
        pack(packed, out);
    }
    return out;
}

Frame decode_frame(std::span<const std::uint8_t> payload, const model::Topology& topology) {
    ByteReader reader(payload);
    Frame frame;
    frame.step = reader.get<std::uint64_t>();
    frame.time = reader.get<double>();
    for (double& value : frame.box) {
        value = reader.get<double>();
    }
    const auto beads = reader.get<std::uint32_t>();
    const auto chains = reader.get<std::uint32_t>();
    const auto contents = reader.get<std::uint32_t>();
    if (beads != topology.bead_count() || chains != topology.chain_count) {
        throw FormatError(std::format("a frame of {} beads in {} chains does not fit a topology of {} beads in {}",
                                      beads, chains, topology.bead_count(), topology.chain_count));
    }
    if ((contents & ~(kHasGraph | kHasVelocities)) != 0) {
        throw FormatError(std::format("a frame says it holds parts {:#x} that this version does not know", contents));
    }
    frame.quantum = reader.get<double>();
    if (!(frame.quantum > 0.0)) {
        throw FormatError("a frame has a grid spacing that is not positive");
    }
    std::vector<std::uint32_t> heads(3 * std::size_t{chains});
    std::vector<std::uint32_t> bonds(3 * (std::size_t{beads} - chains));
    unpack(reader, heads);
    unpack(reader, bonds);
    frame.grid.resize(3 * std::size_t{beads});
    std::size_t head = 0;
    std::size_t bond = 0;
    for (std::size_t plane = 0; plane < 3; ++plane) {
        std::int32_t* values = frame.grid.data() + plane * beads;
        for (std::size_t c = 0; c < chains; ++c) {
            std::int64_t value = unzigzag(heads[head++]);
            values[topology.chain_begin[c]] = static_cast<std::int32_t>(value);
            for (std::size_t i = topology.chain_begin[c] + 1; i < topology.chain_begin[c + 1]; ++i) {
                value += unzigzag(bonds[bond++]);
                if (!std::in_range<std::int32_t>(value)) {
                    throw FormatError(std::format("bead {} of a frame lands beyond the grid", i));
                }
                values[i] = static_cast<std::int32_t>(value);
            }
        }
    }
    if ((contents & kHasGraph) != 0) {
        frame.has_graph = true;
        frame.graph = decode_graph(reader);
        if (frame.graph.z.size() != topology.motif_count()) {
            throw FormatError("a frame's graph does not have the topology's motif count");
        }
    }
    if ((contents & kHasVelocities) != 0) {
        frame.has_velocities = true;
        frame.velocity_quantum = reader.get<double>();
        std::vector<std::uint32_t> packed(3 * std::size_t{beads});
        unpack(reader, packed);
        frame.velocity_grid.resize(packed.size());
        for (std::size_t k = 0; k < packed.size(); ++k) {
            frame.velocity_grid[k] = unzigzag(packed[k]);
        }
    }
    if (reader.remaining() != 0) {
        throw FormatError(std::format("a frame payload has {} bytes left over", reader.remaining()));
    }
    return frame;
}

}  // namespace mnemo::io

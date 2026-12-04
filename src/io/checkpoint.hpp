#pragma once

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "core/state.hpp"
#include "io/record.hpp"
#include "model/topology.hpp"
#include "stickers/graph.hpp"
#include "stickers/reactions.hpp"
#include "stress/tensor.hpp"

namespace mnemo::io {

// Everything a run needs to go on bit for bit, and where its output streams stood. Records, in order:
//   FILE      text: format keys and the effective arg.in
//   TOPOLOGY  as in the streams
//   STATE     u64 step, f64 time, u64 run start step, f64 run start time, f64 box[3], u32 beads,
//             f64 planes x y z vx vy vz fx fy fz
//   LISTS     f64 box[3], u32 beads, f64 planes x y z: the positions of the last neighbour-list build
//   STICKERS  u32 motifs, u8 state per motif, u32 partners (two slots per motif, kNoMotif when empty)
//   TOTALS    f64 bath energy, f64 reaction energy, u64 links, unlinks, to O, to D, refused
//   STREAMS   u32 count, then per stream: u32 name length, name, u64 bytes, records, last step, last offset
//   IMPULSES  only with stress output: u64 steps, f64 virial[9] (xx xy xz yx ... zz), the DPD impulses
//             summed since the last stress row, which the next row averages
//   END       empty: a checkpoint without it is incomplete
struct Checkpoint {
    std::string file_text;
    model::Topology topology;
    std::uint64_t step = 0;
    double time = 0.0;
    std::uint64_t run_start_step = 0;  // 0, or the step of the checkpoint a -from run started at
    double run_start_time = 0.0;
    core::State state;           // box, positions, velocities, forces
    core::State list_reference;  // box and positions of the last neighbour-list build
    stickers::StickerState stickers;
    double bath_energy = 0.0;
    double reaction_energy = 0.0;
    stickers::ReactionCounts counts;
    std::vector<std::pair<std::string, StreamMark>> streams;
    std::optional<stress::ImpulseSum> impulses;  // with stress output only
};

inline constexpr std::string_view kCheckpointName = "checkpoint.mnm";
inline constexpr std::string_view kPreviousCheckpointName = "checkpoint.prev.mnm";
inline constexpr std::string_view kTemporaryCheckpointName = "checkpoint.tmp";

// Writes dir/checkpoint.tmp, then moves checkpoint.mnm to checkpoint.prev.mnm and the new file to
// checkpoint.mnm, so that a complete checkpoint exists at every moment.
void write_checkpoint(const std::filesystem::path& dir, const Checkpoint& checkpoint);

// Reads one checkpoint file; throws FormatError naming the first problem.
[[nodiscard]] Checkpoint read_checkpoint(const std::filesystem::path& path);

// The checkpoints of dir that read cleanly (checkpoint.mnm, checkpoint.tmp, checkpoint.prev.mnm), the
// latest step first. Why any of them could not be read is appended to `problems`.
[[nodiscard]] std::vector<std::pair<std::filesystem::path, Checkpoint>> readable_checkpoints(
    const std::filesystem::path& dir, std::vector<std::string>& problems);

}  // namespace mnemo::io

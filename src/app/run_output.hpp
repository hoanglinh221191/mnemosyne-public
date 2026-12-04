#pragma once

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "core/state.hpp"
#include "io/frame_codec.hpp"
#include "io/record.hpp"
#include "io/text.hpp"
#include "model/topology.hpp"
#include "stickers/graph.hpp"
#include "stickers/reactions.hpp"

namespace mnemo::app {

inline constexpr std::string_view kTrajectoryFile = "traj.mnm";
inline constexpr std::string_view kEventsFile = "events.mnm";
inline constexpr std::string_view kEnergyFile = "energy.mnm";
inline constexpr std::string_view kStressFile = "stress.mnm";

// The streams of a run: traj.mnm (frames), events.mnm (accepted reactions), energy.mnm (energy rows) and,
// with stress output, stress.mnm (pressure-tensor rows, in the layout of energy.mnm). Events and rows are held
// in memory and written as blocks: when a block is full, before every frame (events), and in marks(), so that
// the marks a checkpoint records end on block boundaries.
class RunOutput {
public:
    struct Streams {
        bool trajectory = true;
        bool events = true;
        io::FrameOptions frame;
        std::size_t columns = 0;         // of an energy row
        std::size_t stress_columns = 0;  // of a stress row; 0: no stress.mnm
    };

    // FILE keys of each stream; arg_in is the effective arg.in the FILE records end with.
    struct Headers {
        io::Fields trajectory;
        io::Fields events;
        io::Fields energy;
        std::string arg_in;
        io::Fields stress;
    };

    // A new run: each stream gets its FILE, TOPOLOGY and SEGMENT records, and events.mnm the GRAPH at `step`.
    [[nodiscard]] static RunOutput create(const std::filesystem::path& dir, const model::Topology& topology,
                                          const Streams& streams, const Headers& headers, const io::Fields& segment,
                                          std::uint64_t step, const stickers::StickerState& stickers);

    // A run that goes on: checks every stream against its checkpoint mark before changing any, cuts each back
    // to its mark, and adds a SEGMENT record, and to events.mnm the GRAPH at `step`. Throws io::FormatError
    // when a stream does not fit its mark.
    [[nodiscard]] static RunOutput resume(const std::filesystem::path& dir, const model::Topology& topology,
                                          const Streams& streams,
                                          const std::vector<std::pair<std::string, io::StreamMark>>& marks,
                                          const io::Fields& segment, std::uint64_t step,
                                          const stickers::StickerState& stickers);

    // The file names these streams use.
    [[nodiscard]] static std::vector<std::string> file_names(const Streams& streams);

    void add_events(std::span<const stickers::ReactionEvent> events);
    void add_row(std::uint64_t step, std::span<const std::uint64_t> values);
    void add_stress_row(std::uint64_t step, std::span<const std::uint64_t> values);
    void write_frame(const core::State& state, const stickers::StickerState* stickers, std::uint64_t step,
                     double time);

    // Writes the blocks held in memory, flushes every stream and returns where each stands.
    [[nodiscard]] std::vector<std::pair<std::string, io::StreamMark>> marks();

private:
    RunOutput(const model::Topology& topology, const Streams& streams) : topology_(&topology), streams_(streams) {}

    void write_events();
    void write_rows();
    void write_stress_rows();

    const model::Topology* topology_;
    Streams streams_;
    std::optional<io::RecordWriter> trajectory_;
    std::optional<io::RecordWriter> events_;
    std::optional<io::RecordWriter> energy_;
    std::optional<io::RecordWriter> stress_;
    std::vector<stickers::ReactionEvent> pending_events_;
    std::vector<std::uint64_t> pending_rows_;
    std::uint64_t last_row_step_ = 0;
    std::vector<std::uint64_t> pending_stress_rows_;
    std::uint64_t last_stress_step_ = 0;
};

}  // namespace mnemo::app

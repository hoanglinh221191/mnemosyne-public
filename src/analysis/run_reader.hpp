#pragma once

#include <cstdint>
#include <filesystem>
#include <functional>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "cli/options.hpp"
#include "io/frame_codec.hpp"
#include "io/graph_codec.hpp"
#include "io/record.hpp"
#include "model/topology.hpp"
#include "stickers/reactions.hpp"

namespace mnemo::analysis {

// What a stream's FILE and TOPOLOGY records hold: the topology, the options of the run (its arg.in, read
// back with the arg.in parser) and the time of a step.
struct RunInfo {
    model::Topology topology;
    cli::Options options;
    std::uint64_t run_start_step = 0;
    double run_start_time = 0.0;

    [[nodiscard]] double time_at(std::uint64_t step) const noexcept {
        return run_start_time + static_cast<double>(step - run_start_step) * options.integrator.dt;
    }
};

// Reads a stream's FILE and TOPOLOGY records; throws io::FormatError when they are missing or the file does
// not have this role.
[[nodiscard]] RunInfo read_run_info(io::RecordReader& reader, const std::filesystem::path& path, std::string_view role);

// The intact frames of traj.mnm, decoded in order.
class FrameStream {
public:
    explicit FrameStream(const std::filesystem::path& path);

    [[nodiscard]] const RunInfo& info() const noexcept { return info_; }
    [[nodiscard]] std::optional<io::Frame> next();
    // Empty after a clean end of file.
    [[nodiscard]] const std::string& stop_reason() const noexcept { return reader_.stop_reason(); }

private:
    std::filesystem::path path_;
    io::RecordReader reader_;
    RunInfo info_;
};

// The steps of the intact frames of traj.mnm, without decoding them (payload CRCs are checked).
[[nodiscard]] std::vector<std::uint64_t> frame_steps(const std::filesystem::path& path);

// Replays events.mnm: on_graph for every GRAPH record (the graph at a segment start), on_event for every
// accepted event, in order. Returns the run information; stop_reason gets why the file ended early, if it did.
RunInfo replay_events(const std::filesystem::path& path,
                      const std::function<void(std::uint64_t, const io::GraphSnapshot&)>& on_graph,
                      const std::function<void(const stickers::ReactionEvent&)>& on_event, std::string& stop_reason);

}  // namespace mnemo::analysis

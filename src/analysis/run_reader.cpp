#include "analysis/run_reader.hpp"

#include <charconv>
#include <format>

#include "cli/parse_arguments.hpp"
#include "io/event_codec.hpp"
#include "io/text.hpp"
#include "io/topology_codec.hpp"

namespace mnemo::analysis {
namespace {

template <class Number>
Number number_field(std::string_view text, std::string_view key, const std::filesystem::path& path) {
    const std::string value = io::field_value(text, key);
    Number number{};
    const std::from_chars_result result = std::from_chars(value.data(), value.data() + value.size(), number);
    if (value.empty() || result.ec != std::errc{} || result.ptr != value.data() + value.size()) {
        throw io::FormatError(std::format("{}: the FILE record has no valid {}", path.string(), key));
    }
    return number;
}

}  // namespace

RunInfo read_run_info(io::RecordReader& reader, const std::filesystem::path& path, std::string_view role) {
    const std::optional<io::Record> file = reader.next();
    if (!file || file->kind != io::RecordKind::kFile) {
        throw io::FormatError(std::format("{} does not start with a FILE record{}", path.string(),
                                          reader.stop_reason().empty() ? "" : ": " + reader.stop_reason()));
    }
    const std::string_view text = io::as_text(file->payload);
    if (io::field_value(text, "format") != io::kFormatName || io::field_value(text, "version") != io::kFormatVersion) {
        throw io::FormatError(std::format("{} is not a MNEMOSYNE file of format version {}", path.string(),
                                          io::kFormatVersion));
    }
    if (const std::string found = io::field_value(text, "role"); found != role) {
        throw io::FormatError(std::format("{} has role '{}', not '{}'", path.string(), found, role));
    }
    RunInfo info;
    info.run_start_step = number_field<std::uint64_t>(text, "run_start_step", path);
    info.run_start_time = number_field<double>(text, "run_start_time", path);
    cli::apply_arg_text(io::payload_arg_in(text), path.string() + " [arg.in]", info.options);

    const std::optional<io::Record> topology = reader.next();
    if (!topology || topology->kind != io::RecordKind::kTopology) {
        throw io::FormatError(std::format("{} has no TOPOLOGY record after its FILE record", path.string()));
    }
    info.topology = io::decode_topology(topology->payload);
    return info;
}

FrameStream::FrameStream(const std::filesystem::path& path)
    : path_(path), reader_(path), info_(read_run_info(reader_, path, "traj")) {}

std::optional<io::Frame> FrameStream::next() {
    while (const std::optional<io::Record> record = reader_.next()) {
        if (record->kind == io::RecordKind::kFrame) {
            return io::decode_frame(record->payload, info_.topology);
        }
    }
    return std::nullopt;
}

std::vector<std::uint64_t> frame_steps(const std::filesystem::path& path) {
    io::RecordReader reader(path);
    std::vector<std::uint64_t> steps;
    while (const std::optional<io::Record> record = reader.next()) {
        if (record->kind == io::RecordKind::kFrame) {
            steps.push_back(record->step);
        }
    }
    return steps;
}

RunInfo replay_events(const std::filesystem::path& path,
                      const std::function<void(std::uint64_t, const io::GraphSnapshot&)>& on_graph,
                      const std::function<void(const stickers::ReactionEvent&)>& on_event, std::string& stop_reason) {
    io::RecordReader reader(path);
    RunInfo info = read_run_info(reader, path, "events");
    while (const std::optional<io::Record> record = reader.next()) {
        if (record->kind == io::RecordKind::kGraph) {
            io::ByteReader payload(record->payload);
            const io::GraphSnapshot graph = io::decode_graph(payload);
            if (payload.remaining() != 0 || graph.z.size() != info.topology.motif_count()) {
                throw io::FormatError(std::format("{}: a GRAPH record does not fit the topology", path.string()));
            }
            on_graph(record->step, graph);
        } else if (record->kind == io::RecordKind::kEvents) {
            for (const stickers::ReactionEvent& event : io::decode_events(record->payload)) {
                on_event(event);
            }
        }
    }
    stop_reason = reader.stop_reason();
    return info;
}

}  // namespace mnemo::analysis

#include "app/run_output.hpp"

#include <format>
#include <limits>

#include "io/energy_codec.hpp"
#include "io/event_codec.hpp"
#include "io/graph_codec.hpp"
#include "io/topology_codec.hpp"

namespace mnemo::app {
namespace {

constexpr std::size_t kEventsPerBlock = 4096;
constexpr std::size_t kRowsPerBlock = 256;

io::Bytes graph_payload(const stickers::StickerState& stickers) {
    io::Bytes payload;
    io::encode_graph(io::snapshot_of(stickers), payload);
    return payload;
}

const io::StreamMark& mark_of(const std::vector<std::pair<std::string, io::StreamMark>>& marks, std::string_view name) {
    for (const auto& [stream, mark] : marks) {
        if (stream == name) {
            return mark;
        }
    }
    throw io::FormatError(std::format("the checkpoint has no mark for {}", name));
}

}  // namespace

std::vector<std::string> RunOutput::file_names(const Streams& streams) {
    std::vector<std::string> names;
    if (streams.trajectory) {
        names.emplace_back(kTrajectoryFile);
    }
    if (streams.events) {
        names.emplace_back(kEventsFile);
    }
    names.emplace_back(kEnergyFile);
    if (streams.stress_columns > 0) {
        names.emplace_back(kStressFile);
    }
    return names;
}

RunOutput RunOutput::create(const std::filesystem::path& dir, const model::Topology& topology, const Streams& streams,
                            const Headers& headers, const io::Fields& segment, std::uint64_t step,
                            const stickers::StickerState& stickers) {
    RunOutput output(topology, streams);
    const io::Bytes topology_payload = io::encode_topology(topology);
    const io::Bytes segment_payload = io::text_payload(segment);
    const auto open = [&](std::string_view name, const io::Fields& fields) {
        io::RecordWriter writer = io::RecordWriter::create(dir / name);
        writer.write(io::RecordKind::kFile, step, io::text_payload(fields, headers.arg_in));
        writer.write(io::RecordKind::kTopology, step, topology_payload);
        writer.write(io::RecordKind::kSegment, step, segment_payload);
        return writer;
    };
    if (streams.trajectory) {
        output.trajectory_.emplace(open(kTrajectoryFile, headers.trajectory));
    }
    if (streams.events) {
        output.events_.emplace(open(kEventsFile, headers.events));
        output.events_->write(io::RecordKind::kGraph, step, graph_payload(stickers));
    }
    output.energy_.emplace(open(kEnergyFile, headers.energy));
    if (streams.stress_columns > 0) {
        output.stress_.emplace(open(kStressFile, headers.stress));
    }
    return output;
}

RunOutput RunOutput::resume(const std::filesystem::path& dir, const model::Topology& topology, const Streams& streams,
                            const std::vector<std::pair<std::string, io::StreamMark>>& marks,
                            const io::Fields& segment, std::uint64_t step, const stickers::StickerState& stickers) {
    for (const std::string& name : file_names(streams)) {
        io::check_mark(dir / name, mark_of(marks, name));
    }
    RunOutput output(topology, streams);
    const io::Bytes segment_payload = io::text_payload(segment);
    const auto reopen = [&](std::string_view name) {
        io::RecordWriter writer = io::RecordWriter::resume(dir / name, mark_of(marks, name));
        writer.write(io::RecordKind::kSegment, step, segment_payload);
        return writer;
    };
    if (streams.trajectory) {
        output.trajectory_.emplace(reopen(kTrajectoryFile));
    }
    if (streams.events) {
        output.events_.emplace(reopen(kEventsFile));
        output.events_->write(io::RecordKind::kGraph, step, graph_payload(stickers));
    }
    output.energy_.emplace(reopen(kEnergyFile));
    if (streams.stress_columns > 0) {
        output.stress_.emplace(reopen(kStressFile));
    }
    return output;
}

void RunOutput::add_events(std::span<const stickers::ReactionEvent> events) {
    if (!events_) {
        return;
    }
    for (const stickers::ReactionEvent& event : events) {
        // A block stores step gaps as u32.
        if (!pending_events_.empty() &&
            event.step - pending_events_.back().step > std::numeric_limits<std::uint32_t>::max()) {
            write_events();
        }
        pending_events_.push_back(event);
    }
    if (pending_events_.size() >= kEventsPerBlock) {
        write_events();
    }
}

void RunOutput::add_row(std::uint64_t step, std::span<const std::uint64_t> values) {
    if (values.size() != streams_.columns) {
        throw std::invalid_argument("an energy row has the wrong number of columns");
    }
    pending_rows_.insert(pending_rows_.end(), values.begin(), values.end());
    last_row_step_ = step;
    if (pending_rows_.size() >= kRowsPerBlock * streams_.columns) {
        write_rows();
    }
}

void RunOutput::add_stress_row(std::uint64_t step, std::span<const std::uint64_t> values) {
    if (!stress_ || values.size() != streams_.stress_columns) {
        throw std::invalid_argument("a stress row has the wrong number of columns, or the run has no stress.mnm");
    }
    pending_stress_rows_.insert(pending_stress_rows_.end(), values.begin(), values.end());
    last_stress_step_ = step;
    if (pending_stress_rows_.size() >= kRowsPerBlock * streams_.stress_columns) {
        write_stress_rows();
    }
}

void RunOutput::write_frame(const core::State& state, const stickers::StickerState* stickers, std::uint64_t step,
                            double time) {
    if (!trajectory_) {
        return;
    }
    write_events();
    trajectory_->write(io::RecordKind::kFrame, step,
                       io::encode_frame(*topology_, state, stickers, step, time, streams_.frame));
}

std::vector<std::pair<std::string, io::StreamMark>> RunOutput::marks() {
    write_events();
    write_rows();
    write_stress_rows();
    std::vector<std::pair<std::string, io::StreamMark>> marks;
    for (auto* writer : {&trajectory_, &events_, &energy_, &stress_}) {
        if (*writer) {
            (*writer)->flush();
            marks.emplace_back((*writer)->path().filename().string(), (*writer)->mark());
        }
    }
    return marks;
}

void RunOutput::write_events() {
    if (!events_ || pending_events_.empty()) {
        return;
    }
    events_->write(io::RecordKind::kEvents, pending_events_.back().step, io::encode_events(pending_events_));
    pending_events_.clear();
}

void RunOutput::write_rows() {
    if (pending_rows_.empty()) {
        return;
    }
    energy_->write(io::RecordKind::kEnergy, last_row_step_, io::encode_energy_block(streams_.columns, pending_rows_));
    pending_rows_.clear();
}

// Stress rows are blocks of rows like the energy rows, so they share the ENERGY record kind; the FILE record's
// role (stress) and columns tell them apart.
void RunOutput::write_stress_rows() {
    if (pending_stress_rows_.empty()) {
        return;
    }
    stress_->write(io::RecordKind::kEnergy, last_stress_step_,
                   io::encode_energy_block(streams_.stress_columns, pending_stress_rows_));
    pending_stress_rows_.clear();
}

}  // namespace mnemo::app

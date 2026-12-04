#include "io/checkpoint.hpp"

#include <algorithm>
#include <array>
#include <format>
#include <optional>
#include <stdexcept>

#include "io/topology_codec.hpp"

namespace mnemo::io {
namespace {

void put_box(ByteWriter& writer, const core::Box& box) {
    writer.put(box.lx);
    writer.put(box.ly);
    writer.put(box.lz);
}

core::Box get_box(ByteReader& reader) {
    const auto lx = reader.get<double>();
    const auto ly = reader.get<double>();
    const auto lz = reader.get<double>();
    if (!(lx > 0.0 && ly > 0.0 && lz > 0.0)) {
        throw FormatError("a checkpoint holds a box with an edge that is not positive");
    }
    return core::Box::orthorhombic(lx, ly, lz);
}

template <std::size_t N>
void put_planes(ByteWriter& writer, const core::State& state, const std::array<core::AlignedVector<double> core::State::*, N>& planes) {
    writer.put(checked_cast<std::uint32_t>(state.size(), "the bead count"));
    for (const auto plane : planes) {
        writer.put_array(std::span<const double>(state.*plane));
    }
}

template <std::size_t N>
void get_planes(ByteReader& reader, core::State& state, const std::array<core::AlignedVector<double> core::State::*, N>& planes) {
    state.resize(reader.get<std::uint32_t>());
    for (const auto plane : planes) {
        reader.get_array(std::span<double>(state.*plane));
    }
}

constexpr std::array<core::AlignedVector<double> core::State::*, 9> kStatePlanes{
    &core::State::x,  &core::State::y,  &core::State::z,  &core::State::vx, &core::State::vy,
    &core::State::vz, &core::State::fx, &core::State::fy, &core::State::fz};
constexpr std::array<core::AlignedVector<double> core::State::*, 3> kPositionPlanes{&core::State::x, &core::State::y,
                                                                                     &core::State::z};

Bytes encode_state(const Checkpoint& checkpoint) {
    Bytes out;
    ByteWriter writer(out);
    writer.put(checkpoint.step);
    writer.put(checkpoint.time);
    writer.put(checkpoint.run_start_step);
    writer.put(checkpoint.run_start_time);
    put_box(writer, checkpoint.state.box);
    put_planes(writer, checkpoint.state, kStatePlanes);
    return out;
}

Bytes encode_lists(const Checkpoint& checkpoint) {
    Bytes out;
    ByteWriter writer(out);
    put_box(writer, checkpoint.list_reference.box);
    put_planes(writer, checkpoint.list_reference, kPositionPlanes);
    return out;
}

Bytes encode_stickers(const stickers::StickerState& stickers) {
    Bytes out;
    ByteWriter writer(out);
    writer.put(checked_cast<std::uint32_t>(stickers.z.size(), "the motif count"));
    writer.put_array(std::span<const std::uint8_t>(stickers.z));
    for (std::uint32_t a = 0; a < stickers.graph.motif_count(); ++a) {
        writer.put(stickers.graph.partners(a)[0]);
        writer.put(stickers.graph.partners(a)[1]);
    }
    return out;
}

Bytes encode_totals(const Checkpoint& checkpoint) {
    Bytes out;
    ByteWriter writer(out);
    writer.put(checkpoint.bath_energy);
    writer.put(checkpoint.reaction_energy);
    const stickers::ReactionCounts& counts = checkpoint.counts;
    for (const std::uint64_t count : {counts.links, counts.unlinks, counts.to_o, counts.to_d, counts.refused}) {
        writer.put(count);
    }
    return out;
}

Bytes encode_streams(const Checkpoint& checkpoint) {
    Bytes out;
    ByteWriter writer(out);
    writer.put(checked_cast<std::uint32_t>(checkpoint.streams.size(), "the stream count"));
    for (const auto& [name, mark] : checkpoint.streams) {
        writer.put(checked_cast<std::uint32_t>(name.size(), "a stream name"));
        writer.put_array(std::span<const char>(name));
        for (const std::uint64_t value : {mark.bytes, mark.records, mark.last_step, mark.last_offset}) {
            writer.put(value);
        }
    }
    return out;
}

Bytes encode_impulses(const stress::ImpulseSum& impulses) {
    Bytes out;
    ByteWriter writer(out);
    writer.put(impulses.steps);
    writer.put_array(std::span<const double>(impulses.virial.value));
    return out;
}

void require_empty(const ByteReader& reader, std::string_view record) {
    if (reader.remaining() != 0) {
        throw FormatError(std::format("a checkpoint's {} record has {} bytes left over", record, reader.remaining()));
    }
}

void decode_into(const Record& record, Checkpoint& checkpoint) {
    ByteReader reader(record.payload);
    switch (record.kind) {
    case RecordKind::kFile:
        checkpoint.file_text.assign(record.payload.begin(), record.payload.end());
        return;
    case RecordKind::kTopology:
        checkpoint.topology = decode_topology(record.payload);
        return;
    case RecordKind::kState:
        checkpoint.step = reader.get<std::uint64_t>();
        checkpoint.time = reader.get<double>();
        checkpoint.run_start_step = reader.get<std::uint64_t>();
        checkpoint.run_start_time = reader.get<double>();
        checkpoint.state.box = get_box(reader);
        get_planes(reader, checkpoint.state, kStatePlanes);
        break;
    case RecordKind::kLists:
        checkpoint.list_reference.box = get_box(reader);
        get_planes(reader, checkpoint.list_reference, kPositionPlanes);
        break;
    case RecordKind::kStickers: {
        const auto motifs = reader.get<std::uint32_t>();
        checkpoint.stickers = stickers::make_sticker_state(motifs);
        reader.get_array(std::span<std::uint8_t>(checkpoint.stickers.z));
        std::vector<std::array<std::uint32_t, 2>> partners(motifs);
        for (auto& slots : partners) {
            slots[0] = reader.get<std::uint32_t>();
            slots[1] = reader.get<std::uint32_t>();
        }
        for (std::uint32_t a = 0; a < motifs; ++a) {
            for (const std::uint32_t b : partners[a]) {
                if (b != stickers::kNoMotif && b > a && b < motifs && checkpoint.stickers.graph.can_link(a, b)) {
                    checkpoint.stickers.graph.link(a, b);
                }
            }
        }
        for (std::uint32_t a = 0; a < motifs; ++a) {
            if (checkpoint.stickers.graph.partners(a) != partners[a] || checkpoint.stickers.z[a] > 1) {
                throw FormatError(std::format("motif {} of a checkpoint has partners or a state that do not fit", a));
            }
        }
        break;
    }
    case RecordKind::kTotals:
        checkpoint.bath_energy = reader.get<double>();
        checkpoint.reaction_energy = reader.get<double>();
        for (std::uint64_t* count : {&checkpoint.counts.links, &checkpoint.counts.unlinks, &checkpoint.counts.to_o,
                                     &checkpoint.counts.to_d, &checkpoint.counts.refused}) {
            *count = reader.get<std::uint64_t>();
        }
        break;
    case RecordKind::kStreams: {
        const auto count = reader.get<std::uint32_t>();
        for (std::uint32_t k = 0; k < count; ++k) {
            const std::span<const std::uint8_t> name = reader.take(reader.get<std::uint32_t>());
            StreamMark mark;
            for (std::uint64_t* value : {&mark.bytes, &mark.records, &mark.last_step, &mark.last_offset}) {
                *value = reader.get<std::uint64_t>();
            }
            checkpoint.streams.emplace_back(std::string(name.begin(), name.end()), mark);
        }
        break;
    }
    case RecordKind::kImpulses: {
        stress::ImpulseSum impulses;
        impulses.steps = reader.get<std::uint64_t>();
        reader.get_array(std::span<double>(impulses.virial.value));
        checkpoint.impulses = impulses;
        break;
    }
    default:
        break;
    }
    require_empty(reader, record_kind_name(record.kind));
}

}  // namespace

void write_checkpoint(const std::filesystem::path& dir, const Checkpoint& checkpoint) {
    const std::filesystem::path temporary = dir / kTemporaryCheckpointName;
    const std::filesystem::path current = dir / kCheckpointName;
    const std::filesystem::path previous = dir / kPreviousCheckpointName;
    {
        RecordWriter writer = RecordWriter::create(temporary);
        const std::uint64_t step = checkpoint.step;
        writer.write(RecordKind::kFile, step,
                     std::span<const std::uint8_t>(reinterpret_cast<const std::uint8_t*>(checkpoint.file_text.data()),
                                                   checkpoint.file_text.size()));
        writer.write(RecordKind::kTopology, step, encode_topology(checkpoint.topology));
        writer.write(RecordKind::kState, step, encode_state(checkpoint));
        writer.write(RecordKind::kLists, step, encode_lists(checkpoint));
        writer.write(RecordKind::kStickers, step, encode_stickers(checkpoint.stickers));
        writer.write(RecordKind::kTotals, step, encode_totals(checkpoint));
        writer.write(RecordKind::kStreams, step, encode_streams(checkpoint));
        if (checkpoint.impulses) {
            writer.write(RecordKind::kImpulses, step, encode_impulses(*checkpoint.impulses));
        }
        writer.write(RecordKind::kEnd, step, {});
        writer.flush();
    }
    std::filesystem::remove(previous);
    if (std::filesystem::exists(current)) {
        std::filesystem::rename(current, previous);
    }
    std::filesystem::rename(temporary, current);
}

Checkpoint read_checkpoint(const std::filesystem::path& path) {
    RecordReader reader(path);
    Checkpoint checkpoint;
    constexpr std::array<RecordKind, 8> kOrder{RecordKind::kFile,     RecordKind::kTopology, RecordKind::kState,
                                               RecordKind::kLists,    RecordKind::kStickers, RecordKind::kTotals,
                                               RecordKind::kStreams,  RecordKind::kEnd};
    for (const RecordKind kind : kOrder) {
        std::optional<Record> record = reader.next();
        if (!record) {
            throw FormatError(std::format("{} is incomplete: {}", path.string(),
                                          reader.stop_reason().empty()
                                              ? std::format("it ends before its {} record", record_kind_name(kind))
                                              : reader.stop_reason()));
        }
        // IMPULSES sits between STREAMS and END in a checkpoint of a run with stress output.
        if (kind == RecordKind::kEnd && record->kind == RecordKind::kImpulses && !checkpoint.impulses) {
            try {
                decode_into(*record, checkpoint);
            } catch (const FormatError& error) {
                throw FormatError(std::format("{}: {}", path.string(), error.what()));
            }
            record = reader.next();
            if (!record) {
                throw FormatError(std::format("{} is incomplete: {}", path.string(),
                                              reader.stop_reason().empty() ? std::string("it ends before its END record")
                                                                           : reader.stop_reason()));
            }
        }
        if (record->kind != kind) {
            throw FormatError(std::format("{}: a {} record where the {} record belongs", path.string(),
                                          record_kind_name(record->kind), record_kind_name(kind)));
        }
        try {
            decode_into(*record, checkpoint);
        } catch (const FormatError& error) {
            throw FormatError(std::format("{}: {}", path.string(), error.what()));
        }
    }
    if (checkpoint.state.size() != checkpoint.topology.bead_count() ||
        checkpoint.list_reference.size() != checkpoint.state.size() ||
        checkpoint.stickers.z.size() != checkpoint.topology.motif_count()) {
        throw FormatError(std::format("{}: its state, lists and stickers do not fit its topology", path.string()));
    }
    return checkpoint;
}

std::vector<std::pair<std::filesystem::path, Checkpoint>> readable_checkpoints(const std::filesystem::path& dir,
                                                                               std::vector<std::string>& problems) {
    std::vector<std::pair<std::filesystem::path, Checkpoint>> found;
    for (const std::string_view name : {kCheckpointName, kTemporaryCheckpointName, kPreviousCheckpointName}) {
        const std::filesystem::path path = dir / name;
        if (!std::filesystem::exists(path)) {
            continue;
        }
        try {
            found.emplace_back(path, read_checkpoint(path));
        } catch (const std::exception& error) {
            problems.emplace_back(error.what());
        }
    }
    std::stable_sort(found.begin(), found.end(),
                     [](const auto& left, const auto& right) { return left.second.step > right.second.step; });
    return found;
}

}  // namespace mnemo::io

// -export: one .mnm file to CSV (energy or stress rows, reaction events) or NPY (frames) in -out, or a summary
// of a checkpoint on stdout. Like every reader it stops at the first damaged record and says so; a file cut by
// a crash is exported up to its last intact record.
#include <bit>
#include <charconv>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

#include "app/commands.hpp"
#include "app/frame_range.hpp"
#include "core/output.hpp"
#include "io/checkpoint.hpp"
#include "io/energy_codec.hpp"
#include "io/event_codec.hpp"
#include "io/frame_codec.hpp"
#include "io/graph_codec.hpp"
#include "io/npy.hpp"
#include "io/record.hpp"
#include "io/text.hpp"
#include "io/topology_codec.hpp"

namespace mnemo::app {
namespace {

io::Record read_file_record(io::RecordReader& reader, const std::filesystem::path& path) {
    std::optional<io::Record> file = reader.next();
    if (!file || file->kind != io::RecordKind::kFile) {
        throw io::FormatError(std::format("{} does not start with a FILE record{}", path.string(),
                                          reader.stop_reason().empty() ? "" : ": " + reader.stop_reason()));
    }
    const std::string_view text = io::as_text(file->payload);
    if (io::field_value(text, "format") != io::kFormatName) {
        throw io::FormatError(std::format("{} is not a MNEMOSYNE file", path.string()));
    }
    if (const std::string version = io::field_value(text, "version"); version != io::kFormatVersion) {
        throw io::FormatError(std::format("{} has format version {}; this program reads version {}", path.string(),
                                          version, io::kFormatVersion));
    }
    return *file;
}

model::Topology read_topology(io::RecordReader& reader, const std::filesystem::path& path) {
    const std::optional<io::Record> record = reader.next();
    if (!record || record->kind != io::RecordKind::kTopology) {
        throw io::FormatError(std::format("{} has no TOPOLOGY record after its FILE record", path.string()));
    }
    return io::decode_topology(record->payload);
}

// The files an export writes. Unless keep() is called they are removed again, so that a failed export leaves
// no partial file behind, such as an NPY whose header promises frames it does not hold. Declare it before the
// streams it opens: they must close before it removes their files.
class Outputs {
public:
    Outputs() = default;
    Outputs(const Outputs&) = delete;
    Outputs& operator=(const Outputs&) = delete;
    ~Outputs() {
        if (!keep_) {
            for (const std::filesystem::path& path : paths_) {
                std::error_code ignored;
                std::filesystem::remove(path, ignored);
            }
        }
    }

    std::ofstream open(const std::filesystem::path& path, bool binary = false) {
        paths_.push_back(path);
        std::ofstream out(path, binary ? std::ios::binary : std::ios::out);
        if (!out) {
            throw std::runtime_error(std::format("cannot write {}", path.string()));
        }
        return out;
    }

    void keep() noexcept { keep_ = true; }

private:
    std::vector<std::filesystem::path> paths_;
    bool keep_ = false;
};

std::string stop_note(const io::RecordReader& reader) {
    return reader.stop_reason().empty() ? std::string{} : std::format("\n# read up to {}", reader.stop_reason());
}

std::string export_energy(const io::Record& file, io::RecordReader& reader, const std::filesystem::path& csv_path) {
    const std::vector<io::Column> columns = io::parse_columns(io::field_value(io::as_text(file.payload), "columns"));
    Outputs outputs;
    std::ofstream csv = outputs.open(csv_path);
    for (std::size_t c = 0; c < columns.size(); ++c) {
        csv << (c == 0 ? "" : ",") << columns[c].name;
    }
    csv << '\n';
    std::size_t rows = 0;
    while (const std::optional<io::Record> record = reader.next()) {
        if (record->kind != io::RecordKind::kEnergy) {
            continue;
        }
        const io::EnergyBlock block = io::decode_energy_block(record->payload);
        if (block.columns != columns.size()) {
            throw io::FormatError(std::format("an energy block has {} columns, the file {}", block.columns,
                                              columns.size()));
        }
        for (std::size_t r = 0; r < block.rows; ++r) {
            std::string line;
            for (std::size_t c = 0; c < block.columns; ++c) {
                const std::uint64_t value = block.values[r * block.columns + c];
                line += c == 0 ? "" : ",";
                line += columns[c].type == io::ColumnType::kU64 ? std::to_string(value)
                                                                 : std::format("{:.17g}", std::bit_cast<double>(value));
            }
            csv << line << '\n';
            ++rows;
        }
    }
    outputs.keep();
    return std::format("{} rows to {}{}", rows, csv_path.string(), stop_note(reader));
}

std::string export_events(io::RecordReader& reader, const std::filesystem::path& csv_path) {
    Outputs outputs;
    std::ofstream csv = outputs.open(csv_path);
    csv << "step,kind,a,b\n";
    std::size_t events = 0;
    std::size_t graphs = 0;
    const auto partner = [](std::uint32_t b) { return b == stickers::kNoMotif ? std::string("-1") : std::to_string(b); };
    while (const std::optional<io::Record> record = reader.next()) {
        if (record->kind == io::RecordKind::kGraph) {
            io::ByteReader payload(record->payload);
            const io::GraphSnapshot graph = io::decode_graph(payload);
            if (payload.remaining() != 0) {
                throw io::FormatError(std::format("a GRAPH record has {} bytes left over", payload.remaining()));
            }
            for (const auto& [a, b] : graph.edges) {
                csv << std::format("{},graph_edge,{},{}\n", record->step, a, b);
            }
            for (std::size_t a = 0; a < graph.z.size(); ++a) {
                if (graph.z[a] != 0) {
                    csv << std::format("{},graph_o,{},-1\n", record->step, a);
                }
            }
            ++graphs;
        } else if (record->kind == io::RecordKind::kEvents) {
            for (const stickers::ReactionEvent& event : io::decode_events(record->payload)) {
                csv << std::format("{},{},{},{}\n", event.step, stickers::reaction_kind_name(event.kind), event.a,
                                   partner(event.b));
                ++events;
            }
        }
    }
    outputs.keep();
    return std::format("{} events and {} graph snapshots to {}{}", events, graphs, csv_path.string(), stop_note(reader));
}

void write_doubles(std::ofstream& out, const std::vector<double>& values) {
    out.write(reinterpret_cast<const char*>(values.data()), static_cast<std::streamsize>(values.size() * sizeof(double)));
}

std::string export_trajectory(const std::filesystem::path& path, const model::Topology& topology,
                              const FrameRange& range, const std::filesystem::path& out, const std::string& stem) {
    // Every record is read and checked, payload CRC included, so the export ends at the first damaged record
    // as any reader must. Only the offsets of the frames are kept; the selected ones are read again.
    std::vector<std::uint64_t> frames;
    io::RecordReader scan(path);
    while (const std::optional<io::Record> record = scan.next()) {
        if (record->kind == io::RecordKind::kFrame) {
            frames.push_back(record->offset);
        }
    }
    const std::vector<std::size_t> selected = indices_in(range, frames.size());
    const std::size_t beads = topology.bead_count();
    const std::size_t shape[] = {selected.size(), beads, 3};
    Outputs outputs;
    std::ofstream positions = outputs.open(out / (stem + "_positions.npy"), true);
    positions << io::npy_header(shape);
    std::ofstream table = outputs.open(out / (stem + "_frames.csv"));
    table << "frame,index,step,time,lx,ly,lz\n";
    std::optional<std::ofstream> graph;
    std::optional<std::ofstream> velocities;
    std::vector<double> values(3 * beads);
    for (std::size_t k = 0; k < selected.size(); ++k) {
        const std::size_t index = selected[k];
        const std::optional<io::Record> record = io::read_record_at(path, frames[index]);
        if (!record) {
            throw io::FormatError(std::format("frame {} of {} changed while it was exported", index, path.string()));
        }
        const io::Frame frame = io::decode_frame(record->payload, topology);
        for (std::size_t i = 0; i < beads; ++i) {
            for (std::size_t plane = 0; plane < 3; ++plane) {
                values[3 * i + plane] = frame.position(plane, i);
            }
        }
        write_doubles(positions, values);
        table << std::format("{},{},{},{:.17g},{:.17g},{:.17g},{:.17g}\n", k, index, frame.step, frame.time,
                             frame.box[0], frame.box[1], frame.box[2]);
        if (frame.has_graph) {
            if (!graph) {
                graph.emplace(outputs.open(out / (stem + "_graph.csv")));
                *graph << "frame,step,kind,a,b\n";
            }
            for (const auto& [a, b] : frame.graph.edges) {
                *graph << std::format("{},{},edge,{},{}\n", k, frame.step, a, b);
            }
            for (std::size_t a = 0; a < frame.graph.z.size(); ++a) {
                if (frame.graph.z[a] != 0) {
                    *graph << std::format("{},{},o,{},-1\n", k, frame.step, a);
                }
            }
        }
        if (k == 0 && frame.has_velocities) {
            velocities.emplace(outputs.open(out / (stem + "_velocities.npy"), true));
            *velocities << io::npy_header(shape);
        }
        if (velocities) {
            if (!frame.has_velocities) {
                throw io::FormatError(std::format("frame {} of {} has no velocities, the first did", index,
                                                  path.string()));
            }
            for (std::size_t i = 0; i < beads; ++i) {
                for (std::size_t plane = 0; plane < 3; ++plane) {
                    values[3 * i + plane] = frame.velocity(plane, i);
                }
            }
            write_doubles(*velocities, values);
        }
    }
    outputs.keep();
    return std::format("{} of {} frames to {}{}", selected.size(), frames.size(),
                       (out / (stem + "_positions.npy")).string(), stop_note(scan));
}

void summarize_checkpoint(const std::filesystem::path& path) {
    const io::Checkpoint checkpoint = io::read_checkpoint(path);
    const io::GraphSnapshot graph = io::snapshot_of(checkpoint.stickers);
    std::size_t ordered = 0;
    for (const std::uint8_t z : graph.z) {
        ordered += z;
    }
    print_line("{}: step {}, time {:.9g}; the run started at step {} (time {:.9g})", path.string(), checkpoint.step,
               checkpoint.time, checkpoint.run_start_step, checkpoint.run_start_time);
    print_line("  {} beads in {} chains, {} motifs ({} O, {} edges); box {:.9g} x {:.9g} x {:.9g}",
               checkpoint.topology.bead_count(), checkpoint.topology.chain_count, checkpoint.topology.motif_count(),
               ordered, graph.edges.size(), checkpoint.state.box.lx, checkpoint.state.box.ly, checkpoint.state.box.lz);
    const stickers::ReactionCounts& counts = checkpoint.counts;
    print_line("  bath energy {:.17g}, reaction energy {:.17g}; {} links, {} unlinks, {} to O, {} to D, {} refused",
               checkpoint.bath_energy, checkpoint.reaction_energy, counts.links, counts.unlinks, counts.to_o,
               counts.to_d, counts.refused);
    for (const auto& [name, mark] : checkpoint.streams) {
        print_line("  {}: {} bytes, {} records, last at step {}", name, mark.bytes, mark.records, mark.last_step);
    }
    if (checkpoint.impulses) {
        print_line("  DPD impulses of the {} step(s) since the last stress row: trace of the virial {:.17g}",
                   checkpoint.impulses->steps,
                   checkpoint.impulses->virial(0, 0) + checkpoint.impulses->virial(1, 1) +
                       checkpoint.impulses->virial(2, 2));
    }
    print_text(stdout, io::payload_arg_in(checkpoint.file_text));
}

}  // namespace

int run_export(const cli::Options& options) {
    const std::filesystem::path path(options.export_path);
    io::RecordReader reader(path);
    const io::Record file = read_file_record(reader, path);
    const std::string role = io::field_value(io::as_text(file.payload), "role");
    if (role == "checkpoint") {
        summarize_checkpoint(path);
        return 0;
    }
    const model::Topology topology = read_topology(reader, path);
    const std::filesystem::path out(options.out_dir);
    std::filesystem::create_directories(out);
    const std::string stem = path.stem().string();
    std::string summary;
    if (role == "energy" || role == "stress") {  // stress.mnm holds rows in the layout of energy.mnm
        summary = export_energy(file, reader, out / (stem + ".csv"));
    } else if (role == "events") {
        summary = export_events(reader, out / (stem + ".csv"));
    } else if (role == "traj") {
        summary = export_trajectory(path, topology, parse_frame_range(options.frames, "-frames"), out, stem);
    } else {
        throw io::FormatError(std::format("{} has role '{}', which -export does not know", path.string(), role));
    }
    if (!options.quiet) {
        print_line("{}", summary);
    }
    return 0;
}

}  // namespace mnemo::app

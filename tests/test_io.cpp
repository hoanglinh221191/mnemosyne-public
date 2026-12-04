#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <limits>
#include <span>
#include <string>
#include <utility>
#include <vector>

#include "io/bitpack.hpp"
#include "io/checkpoint.hpp"
#include "io/crc32c.hpp"
#include "io/energy_codec.hpp"
#include "io/event_codec.hpp"
#include "io/frame_codec.hpp"
#include "io/lock.hpp"
#include "io/record.hpp"
#include "io/text.hpp"
#include "io/topology_codec.hpp"
#include "md/velocities.hpp"
#include "model/lattice_init.hpp"
#include "model/topology.hpp"
#include "rng/pcg32.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"

namespace mnemo {
namespace {

io::Bytes bytes_of(std::string_view text) { return io::Bytes(text.begin(), text.end()); }

struct Sample {
    model::Topology topology;
    core::State state;
    stickers::StickerState stickers;
};

// Eight 8-bead chains with one motif each (a lattice start needs a cubic bead count), two edges and an
// O motif.
Sample sample() {
    Sample s{model::make_uniform_topology(8, {8, 1, 4}), {}, stickers::make_sticker_state(8)};
    s.state = model::make_lattice_state(s.topology, 0.5, 0.3, 9);
    md::assign_maxwell_boltzmann(s.state, 1.0, 1.0, 9);
    s.state.x[5] += 40.0;  // an unwrapped coordinate far outside the box
    s.stickers.graph.link(0, 2);
    s.stickers.graph.link(1, 2);
    s.stickers.z[1] = 1;
    return s;
}

}  // namespace

MNEMO_TEST(crc32c_matches_the_check_value) {
    CHECK(io::crc32c(bytes_of("123456789")) == 0xE3069283U);
    CHECK(io::crc32c(bytes_of("456789"), io::crc32c(bytes_of("123"))) == 0xE3069283U);
    CHECK(io::crc32c({}) == 0U);
}

MNEMO_TEST(bit_packing_round_trips_every_width) {
    rng::Pcg32 random(5, 1);
    for (unsigned width = 0; width <= 32; ++width) {
        for (const std::size_t count : {std::size_t{1}, std::size_t{127}, std::size_t{128}, std::size_t{300}}) {
            std::vector<std::uint32_t> values(count);
            for (std::uint32_t& value : values) {
                const std::uint64_t mask = width == 32 ? 0xFFFFFFFFULL : (1ULL << width) - 1;
                value = static_cast<std::uint32_t>(random.next_u32() & mask);
            }
            if (width > 0) {
                values[count / 2] = static_cast<std::uint32_t>(width == 32 ? 0xFFFFFFFFULL : (1ULL << width) - 1);
            }
            io::Bytes packed;
            io::pack(values, packed);
            io::ByteReader reader(packed);
            std::vector<std::uint32_t> back(count);
            io::unpack(reader, back);
            CHECK(back == values);
            CHECK(reader.remaining() == 0);
        }
    }
    for (const std::int32_t value : {0, 1, -1, 1000, -1000, std::numeric_limits<std::int32_t>::max(),
                                     std::numeric_limits<std::int32_t>::min()}) {
        CHECK(io::unzigzag(io::zigzag(value)) == value);
    }
    CHECK(io::zigzag(-1) == 1U && io::zigzag(1) == 2U);
}

MNEMO_TEST(frame_round_trip_returns_the_grid_exactly) {
    const Sample s = sample();
    const io::FrameOptions options{1e-3, true, 1e-3};
    const io::Bytes payload = io::encode_frame(s.topology, s.state, &s.stickers, 77, 0.385, options);
    const io::Frame frame = io::decode_frame(payload, s.topology);
    CHECK(frame.step == 77 && frame.time == 0.385 && frame.box[0] == s.state.box.lx);
    const core::AlignedVector<double>* planes[] = {&s.state.x, &s.state.y, &s.state.z};
    const core::AlignedVector<double>* velocities[] = {&s.state.vx, &s.state.vy, &s.state.vz};
    double worst = 0.0;
    double worst_velocity = 0.0;
    bool exact = true;
    for (std::size_t plane = 0; plane < 3; ++plane) {
        for (std::size_t i = 0; i < s.state.size(); ++i) {
            const double x = (*planes[plane])[i];
            exact = exact && frame.grid[plane * s.state.size() + i] == std::llround(x / options.quantum);
            worst = test::worst_of(worst, std::abs(frame.position(plane, i) - x));
            worst_velocity = test::worst_of(worst_velocity, std::abs(frame.velocity(plane, i) - (*velocities[plane])[i]));
        }
    }
    test::note(std::format("{} bytes for {} beads; worst position error {:.2e}", payload.size(), s.state.size(), worst));
    CHECK(exact);
    CHECK(worst <= 0.5 * options.quantum * (1.0 + 1e-9));
    CHECK(worst_velocity <= 0.5 * options.velocity_quantum * (1.0 + 1e-9));
    CHECK(frame.has_graph && frame.graph == io::snapshot_of(s.stickers));

    core::State far = s.state;
    far.y[3] = 3e6;  // beyond 2^31 grid steps of 1e-3
    CHECK_THROWS((void)io::encode_frame(s.topology, far, nullptr, 0, 0.0, options), std::domain_error);
    io::Bytes cut = payload;
    cut.pop_back();
    CHECK_THROWS((void)io::decode_frame(cut, s.topology), io::FormatError);
}

MNEMO_TEST(events_energy_and_topology_round_trip) {
    using stickers::ReactionKind;
    const std::vector<stickers::ReactionEvent> events{{10, 0, 3, ReactionKind::kLink},
                                                      {10, 2, stickers::kNoMotif, ReactionKind::kToO},
                                                      {12, 0, 3, ReactionKind::kUnlink},
                                                      {5000000000ULL, 1, stickers::kNoMotif, ReactionKind::kToD}};
    CHECK(io::decode_events(io::encode_events(std::span(events).first(3))) ==
          std::vector<stickers::ReactionEvent>(events.begin(), events.begin() + 3));
    CHECK_THROWS((void)io::encode_events(events), io::FormatError);  // a step gap beyond u32

    const std::vector<io::Column> columns{{"step", io::ColumnType::kU64}, {"energy", io::ColumnType::kF64}};
    CHECK(io::columns_text(columns) == "step:u64,energy:f64");
    const std::vector<io::Column> parsed = io::parse_columns("step:u64,energy:f64");
    CHECK(parsed.size() == 2 && parsed[1].name == "energy" && parsed[1].type == io::ColumnType::kF64);
    const std::vector<std::uint64_t> values{1, std::bit_cast<std::uint64_t>(-2.5), 2, std::bit_cast<std::uint64_t>(3.0)};
    const io::EnergyBlock block = io::decode_energy_block(io::encode_energy_block(2, values));
    CHECK(block.rows == 2 && block.columns == 2 && block.values == values);

    const model::Topology topology = model::make_uniform_topology(4, {10, 2, 3});
    CHECK(io::same_topology(io::decode_topology(io::encode_topology(topology)), topology));
    model::Topology empty_chain;  // a frame would write a head past the end of its grid
    empty_chain.chain_count = 2;
    empty_chain.chain_begin = {0, 4, 4};
    empty_chain.bead_motif.assign(4, -1);
    CHECK_THROWS((void)io::decode_topology(io::encode_topology(empty_chain)), io::FormatError);
}

MNEMO_TEST(record_reader_stops_at_a_cut_tail_or_a_damaged_record) {
    const test::TempDir dir("records");
    const std::filesystem::path path = dir.path() / "stream.mnm";
    {
        io::RecordWriter writer = io::RecordWriter::create(path);
        writer.write(io::RecordKind::kFile, 0, bytes_of("format=mnemo\n"));
        writer.write(io::RecordKind::kFrame, 5, bytes_of("first payload"));
        writer.write(io::RecordKind::kFrame, 10, bytes_of("second payload"));
        writer.flush();
        CHECK(writer.mark().records == 3 && writer.mark().last_step == 10);
    }
    const auto count = [&path] {
        io::RecordReader reader(path);
        std::size_t records = 0;
        while (reader.next()) {
            ++records;
        }
        return std::pair<std::size_t, std::string>{records, reader.stop_reason()};
    };
    std::pair<std::size_t, std::string> result = count();
    CHECK(result.first == 3 && result.second.empty());

    std::filesystem::resize_file(path, std::filesystem::file_size(path) - 3);  // a crash during the last write
    result = count();
    test::note("cut tail: " + result.second);
    CHECK(result.first == 2 && result.second.find("cut tail") != std::string::npos);

    test::flip_byte(path, io::kRecordHeaderBytes + 13 + io::kRecordHeaderBytes + 2);  // in the first FRAME payload
    result = count();
    test::note("damage: " + result.second);
    CHECK(result.first == 1 && result.second.find("payload CRC") != std::string::npos);
}

MNEMO_TEST(checkpoint_round_trips_and_falls_back_to_the_previous_one) {
    const test::TempDir dir("checkpoints");
    const Sample s = sample();
    io::Checkpoint checkpoint;
    checkpoint.file_text = "format=mnemo\nrole=checkpoint\n[arg.in]\n-run\n";
    checkpoint.topology = s.topology;
    checkpoint.time = 1.5;
    checkpoint.run_start_step = 100;
    checkpoint.state = s.state;
    checkpoint.list_reference = s.state;
    checkpoint.stickers = s.stickers;
    checkpoint.bath_energy = -3.25;
    checkpoint.counts.links = 7;
    checkpoint.streams = {{"traj.mnm", {100, 4, 300, 60}}};
    for (const std::uint64_t step : {200U, 300U}) {
        checkpoint.step = step;
        io::write_checkpoint(dir.path(), checkpoint);
    }
    const io::Checkpoint back = io::read_checkpoint(dir.path() / io::kCheckpointName);
    CHECK(back.step == 300 && back.time == 1.5 && back.run_start_step == 100 && back.bath_energy == -3.25);
    CHECK(back.state.x == s.state.x && back.state.vz == s.state.vz && back.state.fy == s.state.fy);
    CHECK(io::snapshot_of(back.stickers) == io::snapshot_of(s.stickers) && back.counts.links == 7);
    CHECK(back.streams.size() == 1 && back.streams[0].second.last_offset == 60);
    CHECK(io::payload_arg_in(back.file_text) == "-run\n");

    test::flip_byte(dir.path() / io::kCheckpointName, 400);  // damage the newest
    std::vector<std::string> problems;
    const auto readable = io::readable_checkpoints(dir.path(), problems);
    CHECK(readable.size() == 1 && readable[0].second.step == 200 && problems.size() == 1);
}

MNEMO_TEST(directory_lock_admits_one_run) {
    const test::TempDir dir("lock");
    {
        const io::DirectoryLock lock(dir.path());
        CHECK_THROWS(io::DirectoryLock second(dir.path()), std::runtime_error);
    }
    const io::DirectoryLock again(dir.path());
    CHECK(std::filesystem::exists(dir.path() / "mnemo.lock"));
}

}  // namespace mnemo

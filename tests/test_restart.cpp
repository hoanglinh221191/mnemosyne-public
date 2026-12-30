#include <algorithm>
#include <array>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "app/commands.hpp"
#include "cli/options.hpp"
#include "io/checkpoint.hpp"
#include "io/energy_codec.hpp"
#include "io/event_codec.hpp"
#include "io/record.hpp"
#include "io/text.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"

namespace mnemo {
namespace {

// 512 beads with stickers that react often, frames with velocities, a checkpoint every 150 steps, and stress
// rows every 7 steps, so that checkpoints fall between rows, with DPD impulses summed but not yet averaged.
cli::Options run_options(const std::filesystem::path& out, std::size_t steps, std::size_t threads) {
    cli::Options options;
    options.command = cli::Command::kRun;
    options.system.chains = 16;
    options.force_field.bend = {.kappa_spacer = 0.5, .kappa_d = 1.0, .kappa_o = 3.0, .delta = 0.1};
    options.stickers.bond_rate = 20.0;
    options.stickers.switch_rate = 2.0;
    options.stickers.dg0 = 0.5;
    options.steps = steps;
    options.thermo_every = 50;
    options.traj_every = 150;
    options.traj_velocities = true;
    options.checkpoint_every = 150;
    options.stress_every = 7;
    options.threads = threads;
    options.out_dir = out.string();
    options.quiet = true;
    return options;
}

// Records of the given kinds, in order.
std::vector<std::pair<io::RecordKind, io::Bytes>> records_of(const std::filesystem::path& path,
                                                             std::initializer_list<io::RecordKind> kinds) {
    io::RecordReader reader(path);
    std::vector<std::pair<io::RecordKind, io::Bytes>> records;
    while (std::optional<io::Record> record = reader.next()) {
        for (const io::RecordKind kind : kinds) {
            if (record->kind == kind) {
                records.emplace_back(kind, std::move(record->payload));
            }
        }
    }
    CHECK(reader.stop_reason().empty());
    return records;
}

// What a stream holds, whatever blocks a run cut it into (each checkpoint ends a block): the rows of its ENERGY
// records one after another, or the events of its EVENTS records.
std::vector<std::uint64_t> rows_of(const std::filesystem::path& path) {
    std::vector<std::uint64_t> rows;
    for (const auto& [kind, payload] : records_of(path, {io::RecordKind::kEnergy})) {
        const io::EnergyBlock block = io::decode_energy_block(payload);
        rows.insert(rows.end(), block.values.begin(), block.values.end());
    }
    return rows;
}

std::vector<stickers::ReactionEvent> events_of(const std::filesystem::path& path) {
    std::vector<stickers::ReactionEvent> events;
    for (const auto& [kind, payload] : records_of(path, {io::RecordKind::kEvents})) {
        const std::vector<stickers::ReactionEvent> block = io::decode_events(payload);
        events.insert(events.end(), block.begin(), block.end());
    }
    return events;
}

}  // namespace

MNEMO_TEST(continued_run_is_the_same_run_bit_for_bit) {
    // 600 steps in one go against 300 steps, a crash and a continuation. The continuation finds a cut record
    // at the end of traj.mnm and its newest checkpoint damaged, so it goes back to the one before (step 150),
    // cuts every stream back to that checkpoint's marks and runs on with another thread count. Frames
    // (with velocities), reactions, energy rows, stress rows and the final state must still be those of the
    // single run.
    const test::TempDir dir("restart");
    const std::filesystem::path straight = dir.path() / "straight";
    const std::filesystem::path pieces = dir.path() / "pieces";
    CHECK(app::run_md(run_options(straight, 600, 2)) == 0);
    CHECK(app::run_md(run_options(pieces, 300, 2)) == 0);
    std::ofstream(pieces / "traj.mnm", std::ios::binary | std::ios::app) << "MNMO half a record";
    test::flip_byte(pieces / io::kCheckpointName, 1000);
    cli::Options more = run_options(pieces, 600, 3);
    more.continue_run = true;
    CHECK(app::run_md(more) == 0);

    constexpr auto kFrame = io::RecordKind::kFrame;
    constexpr auto kEvents = io::RecordKind::kEvents;
    constexpr auto kEnergy = io::RecordKind::kEnergy;
    for (const char* name : {"traj.mnm", "events.mnm", "energy.mnm", "stress.mnm"}) {
        const auto one = records_of(straight / name, {kFrame, kEvents, kEnergy});
        const auto two = records_of(pieces / name, {kFrame, kEvents, kEnergy});
        test::note(std::format("{}: {} data records", name, one.size()));
        CHECK(!one.empty());
        CHECK(one == two);
    }
    const auto final_state = [](const std::filesystem::path& run) {
        return records_of(run / io::kCheckpointName, {io::RecordKind::kState, io::RecordKind::kStickers,
                                                      io::RecordKind::kTotals, io::RecordKind::kImpulses});
    };
    CHECK(final_state(straight) == final_state(pieces));
    CHECK(io::read_checkpoint(pieces / io::kCheckpointName).impulses->steps == 600 % 7);
    std::vector<std::string> segments;
    for (const auto& [kind, payload] : records_of(pieces / "energy.mnm", {io::RecordKind::kSegment})) {
        segments.push_back(io::field_value(io::as_text(payload), "step") + " " +
                           io::field_value(io::as_text(payload), "reason"));
    }
    CHECK((segments == std::vector<std::string>{"0 new", "150 continue"}));
}

MNEMO_TEST(max_hours_stops_at_a_checkpoint_and_continues_bit_for_bit) {
    // A wall-time limit far below one step stops the run after its first step, off every row, frame and checkpoint
    // interval, with exit code 3 and a checkpoint there; -continue then runs to the end as the single run did.
    const test::TempDir dir("max_hours");
    const std::filesystem::path straight = dir.path() / "straight";
    const std::filesystem::path pieces = dir.path() / "pieces";
    CHECK(app::run_md(run_options(straight, 300, 2)) == 0);
    cli::Options limited = run_options(pieces, 300, 2);
    limited.max_hours = 1e-12;
    CHECK(app::run_md(limited) == app::kExitTimeLimit);
    CHECK(io::read_checkpoint(pieces / io::kCheckpointName).step == 1);
    limited.continue_run = true;
    CHECK(app::run_md(limited) == app::kExitTimeLimit);  // -continue under the limit again: one more step
    CHECK(io::read_checkpoint(pieces / io::kCheckpointName).step == 2);
    cli::Options more = run_options(pieces, 300, 2);
    more.continue_run = true;
    CHECK(app::run_md(more) == 0);
    // The early checkpoints cut the pieces' rows and events into other blocks, so compare what the streams hold.
    CHECK(records_of(straight / "traj.mnm", {io::RecordKind::kFrame}) ==
          records_of(pieces / "traj.mnm", {io::RecordKind::kFrame}));
    for (const char* name : {"energy.mnm", "stress.mnm"}) {
        CHECK(!rows_of(straight / name).empty() && rows_of(straight / name) == rows_of(pieces / name));
    }
    CHECK(!events_of(straight / "events.mnm").empty());
    CHECK(events_of(straight / "events.mnm") == events_of(pieces / "events.mnm"));
    const auto final_state = [](const std::filesystem::path& run) {
        return records_of(run / io::kCheckpointName, {io::RecordKind::kState, io::RecordKind::kStickers,
                                                      io::RecordKind::kTotals, io::RecordKind::kImpulses});
    };
    CHECK(final_state(straight) == final_state(pieces));
}

MNEMO_TEST(run_from_a_checkpoint_starts_a_new_run_and_refusals_hold) {
    const test::TempDir dir("from");
    const std::filesystem::path parent = dir.path() / "parent";
    CHECK(app::run_md(run_options(parent, 300, 1)) == 0);
    cli::Options child = run_options(dir.path() / "child", 100, 1);
    child.integrator.kt = 1.2;
    child.from = (parent / io::kCheckpointName).string();
    CHECK(app::run_md(child) == 0);

    io::RecordReader reader(dir.path() / "child" / "energy.mnm");
    const std::optional<io::Record> file = reader.next();
    CHECK(file && io::field_value(io::as_text(file->payload), "origin_step") == "300");
    const io::Checkpoint end = io::read_checkpoint(dir.path() / "child" / io::kCheckpointName);
    CHECK(end.step == 400 && end.run_start_step == 300);
    const auto blocks = records_of(dir.path() / "child" / "energy.mnm", {io::RecordKind::kEnergy});
    const io::EnergyBlock first = io::decode_energy_block(blocks.front().second);
    CHECK(first.values[0] == 300);  // the first row is the parent's last state, step 300

    // A new run will not start over another; a continuation needs the options its run started with.
    CHECK_THROWS(app::run_md(run_options(parent, 300, 1)), std::runtime_error);
    cli::Options changed = run_options(parent, 400, 1);
    changed.continue_run = true;
    changed.integrator.kt = 1.1;
    CHECK_THROWS(app::run_md(changed), std::runtime_error);
    // Asked to end where it already is, it leaves the files alone.
    const auto size = std::filesystem::file_size(parent / "traj.mnm");
    cli::Options again = run_options(parent, 300, 1);
    again.continue_run = true;
    CHECK(app::run_md(again) == 0);
    CHECK(std::filesystem::file_size(parent / "traj.mnm") == size);
}

MNEMO_TEST(branch_with_forbidden_links_restarts_bit_for_bit_and_no_old_pair_returns) {
    // A strained branch whose starting pairs may not link again, in one go and stopped twice: the same events, stress
    // rows and end state. No pair of the start links, others do. Without the option the start's pairs do come back, and
    // the two branches agree up to the first of them. Going on without the option is refused, and so is a file of
    // another topology.
    const test::TempDir dir("forbid");
    const std::filesystem::path parent = dir.path() / "parent";
    CHECK(app::run_md(run_options(parent, 600, 1)) == 0);
    const std::string origin = (parent / io::kCheckpointName).string();
    const auto branch = [&](const char* name, std::size_t steps, bool ban) {
        cli::Options o = run_options(dir.path() / name, steps, 1);
        o.from = origin;
        o.strain.axis = 1;
        o.strain.hencky = 0.05;
        o.forbid_links = ban ? origin : std::string();
        return o;
    };
    CHECK(app::run_md(branch("open", 600, false)) == 0);
    CHECK(app::run_md(branch("straight", 600, true)) == 0);
    for (const std::size_t steps : {std::size_t{200}, std::size_t{350}, std::size_t{600}}) {
        cli::Options piece = branch("pieces", steps, true);
        piece.continue_run = steps != 200;
        CHECK(app::run_md(piece) == 0);
    }
    const std::filesystem::path straight = dir.path() / "straight";
    const std::filesystem::path pieces = dir.path() / "pieces";
    const auto events = events_of(straight / "events.mnm");
    CHECK(events == events_of(pieces / "events.mnm"));
    CHECK(rows_of(straight / "stress.mnm") == rows_of(pieces / "stress.mnm"));
    const auto final_state = [](const std::filesystem::path& run) {
        return records_of(run / io::kCheckpointName,
                          {io::RecordKind::kState, io::RecordKind::kStickers, io::RecordKind::kTotals});
    };
    CHECK(final_state(straight) == final_state(pieces));
    const stickers::StickerGraph start = io::read_checkpoint(origin).stickers.graph;
    const auto returns = [&start](const stickers::ReactionEvent& e) {
        return e.kind == stickers::ReactionKind::kLink && start.has_edge(e.a, e.b);
    };
    const auto links = std::ranges::count_if(events, [](const auto& e) { return e.kind == stickers::ReactionKind::kLink; });
    CHECK(std::ranges::none_of(events, returns) && links > 0);
    const auto open = events_of(dir.path() / "open" / "events.mnm");
    const auto first = std::ranges::find_if(open, returns);
    CHECK(first != open.end());
    CHECK(static_cast<std::size_t>(first - open.begin()) <= events.size() && std::equal(open.begin(), first, events.begin()));
    test::note(std::format("{} edges at the start; {} links with the ban, none of them old; {} of {} events before the "
                           "first return",
                           start.edge_count(), links, first - open.begin(), open.size()));
    cli::Options dropped = branch("pieces", 700, false);
    dropped.continue_run = true;
    CHECK_THROWS(app::run_md(dropped), std::runtime_error);
    cli::Options other = run_options(dir.path() / "other", 10, 1);
    other.system.chains = 8;
    other.forbid_links = origin;
    CHECK_THROWS(app::run_md(other), std::runtime_error);
}

MNEMO_TEST(branch_with_only_links_restarts_bit_for_bit_and_keeps_to_the_given_pairs) {
    // A branch whose linked motifs may link only as in the start, in one go and stopped twice: the same events and end
    // state, and no link outside the rule, which the open branch does make. Going on without the option is refused, and
    // so is a file of another topology.
    const test::TempDir dir("only");
    const std::filesystem::path parent = dir.path() / "parent";
    CHECK(app::run_md(run_options(parent, 600, 1)) == 0);
    const std::string origin = (parent / io::kCheckpointName).string();
    const auto branch = [&](const char* name, std::size_t steps, bool rule) {
        cli::Options o = run_options(dir.path() / name, steps, 1);
        o.from = origin;
        o.only_links = rule ? origin : std::string();
        return o;
    };
    CHECK(app::run_md(branch("open", 600, false)) == 0);
    CHECK(app::run_md(branch("straight", 600, true)) == 0);
    for (const std::size_t steps : {std::size_t{200}, std::size_t{350}, std::size_t{600}}) {
        cli::Options piece = branch("pieces", steps, true);
        piece.continue_run = steps != 200;
        CHECK(app::run_md(piece) == 0);
    }
    const auto events = events_of(dir.path() / "straight" / "events.mnm");
    CHECK(events == events_of(dir.path() / "pieces" / "events.mnm"));
    const auto final_state = [&dir](const char* run) {
        return records_of(dir.path() / run / io::kCheckpointName,
                          {io::RecordKind::kState, io::RecordKind::kStickers, io::RecordKind::kTotals});
    };
    CHECK(final_state("straight") == final_state("pieces"));
    const stickers::StickerGraph start = io::read_checkpoint(origin).stickers.graph;
    const auto outside = [&start](const stickers::ReactionEvent& e) {
        return e.kind == stickers::ReactionKind::kLink && (start.degree(e.a) != 0 || start.degree(e.b) != 0) &&
               !start.has_edge(e.a, e.b);
    };
    const auto links = std::ranges::count_if(events, [](const auto& e) { return e.kind == stickers::ReactionKind::kLink; });
    const auto open = events_of(dir.path() / "open" / "events.mnm");
    CHECK(links > 0 && std::ranges::none_of(events, outside) && std::ranges::any_of(open, outside));
    test::note(std::format("{} edges at the start; {} links under the rule, none outside it; {} outside it without the rule",
                           start.edge_count(), links, std::ranges::count_if(open, outside)));
    cli::Options dropped = branch("pieces", 700, false);
    dropped.continue_run = true;
    CHECK_THROWS(app::run_md(dropped), std::runtime_error);
    cli::Options other = run_options(dir.path() / "other", 10, 1);
    other.system.chains = 8;
    other.only_links = origin;
    CHECK_THROWS(app::run_md(other), std::runtime_error);
}

MNEMO_TEST(gas_start_runs_with_every_motif_ordered) {
    // 30 chains of 9 beads (270, not a cube, which the lattice start refuses) at density 0.02, every motif O
    // from the start and no switching: every motif is still O at the end. The continuation names another
    // start, which it may, since only the checkpoint matters then.
    const test::TempDir dir("gas");
    cli::Options options = run_options(dir.path() / "gas", 200, 1);
    options.system.chains = 30;
    options.system.beads_per_chain = 9;
    options.system.motifs_per_chain = 1;
    options.system.density = 0.02;
    options.system.start = cli::Start::kGas;
    options.system.start_motif_state = 1;
    options.stickers.switch_rate = 0.0;
    CHECK(app::run_md(options) == 0);
    cli::Options more = options;
    more.steps = 300;
    more.continue_run = true;
    more.system.start = cli::Start::kLattice;
    more.system.start_motif_state = 0;
    CHECK(app::run_md(more) == 0);
    const io::Checkpoint end = io::read_checkpoint(dir.path() / "gas" / io::kCheckpointName);
    CHECK(end.step == 300 && end.state.size() == 270);
    CHECK(std::ranges::all_of(end.stickers.z, [](std::uint8_t z) { return z == 1; }));
}

MNEMO_TEST(trajectory_export_stops_at_a_damaged_frame) {
    // Frames 0-6; frame 3 damaged. Like any reader, the export keeps frames 0-2 and nothing after the damage,
    // also when asked for later frames only, and its NPY header counts exactly the frames it holds.
    const test::TempDir dir("export");
    cli::Options options = run_options(dir.path() / "run", 300, 1);
    options.traj_every = 50;
    CHECK(app::run_md(options) == 0);
    const std::filesystem::path traj = dir.path() / "run" / "traj.mnm";
    std::vector<std::uint64_t> frames;
    {
        io::RecordReader reader(traj);
        while (const std::optional<io::Record> record = reader.next(true)) {
            if (record->kind == io::RecordKind::kFrame) {
                frames.push_back(record->offset);
            }
        }
    }
    CHECK(frames.size() == 7);
    test::flip_byte(traj, frames[3] + io::kRecordHeaderBytes + 100);
    const auto exported = [&](const std::string& range, const std::string& name) {
        cli::Options request;
        request.command = cli::Command::kExport;
        request.export_path = traj.string();
        request.frames = range;
        request.out_dir = (dir.path() / name).string();
        request.quiet = true;
        CHECK(app::run_export(request) == 0);
        const std::filesystem::path npy = dir.path() / name / "traj_positions.npy";
        std::ifstream in(npy, std::ios::binary);
        std::array<unsigned char, 10> head{};
        in.read(reinterpret_cast<char*>(head.data()), 10);
        const std::size_t header = 10 + static_cast<std::size_t>(head[8] | (head[9] << 8));
        const std::size_t frame_bytes = 512 * 3 * sizeof(double);
        const std::uintmax_t bytes = std::filesystem::file_size(npy) - header;
        CHECK(bytes % frame_bytes == 0);
        return bytes / frame_bytes;
    };
    CHECK(exported("", "all") == 3);
    CHECK(exported("4:", "late") == 0);
}

}  // namespace mnemo

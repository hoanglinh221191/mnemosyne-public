// -run: molecular dynamics. A new run starts from the beads -start places, with Maxwell-Boltzmann velocities,
// every motif D and no sticker edge; -continue goes on with the run in -out from its newest usable checkpoint,
// and -from starts a new run from a checkpoint. Everything goes to -out: arg.in, mnemo.log, traj.mnm,
// events.mnm, energy.mnm and the checkpoints (docs/io_formats.md).
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "app/commands.hpp"
#include "app/run_output.hpp"
#include "app/run_start.hpp"
#include "cli/parse_arguments.hpp"
#include "core/output.hpp"
#include "core/state.hpp"
#include "core/version.hpp"
#include "exec/executor.hpp"
#include "forces/force_field.hpp"
#include "io/checkpoint.hpp"
#include "io/energy_codec.hpp"
#include "io/lock.hpp"
#include "io/text.hpp"
#include "io/topology_codec.hpp"
#include "md/integrator.hpp"
#include "md/strain.hpp"
#include "md/velocities.hpp"
#include "model/topology.hpp"
#include "simd/isa.hpp"
#include "stickers/graph.hpp"
#include "stickers/model.hpp"
#include "stress/pressure.hpp"
#include "stress/rows.hpp"

namespace mnemo::app {
namespace {

// Progress lines go to stdout (unless quiet) and to mnemo.log, which every segment of a run appends to.
class RunLog {
public:
    RunLog(const std::filesystem::path& path, bool quiet) : file_(path, std::ios::app), quiet_(quiet) {
        if (!file_) {
            throw std::runtime_error(std::format("cannot write {}", path.string()));
        }
    }

    void line(std::string_view text) {
        if (!quiet_) {
            print_text(stdout, text);
            print_text(stdout, "\n");
        }
        file_ << text << '\n';
        file_.flush();
    }

private:
    std::ofstream file_;
    bool quiet_;
};

// The DPD thermostat, plain Hamiltonian dynamics and the reaction step keep the total momentum, which
// starts at zero, so three degrees of freedom are frozen; the Langevin control does not keep it.
std::size_t degrees_of_freedom(std::size_t beads, md::Thermostat thermostat) {
    return thermostat == md::Thermostat::kLangevin ? 3 * beads : 3 * beads - 3;
}

struct GraphCounts {
    std::uint64_t edges = 0;
    std::uint64_t oo_edges = 0;
    std::uint64_t o_motifs = 0;
};

GraphCounts count_graph(const stickers::StickerState& stickers) {
    GraphCounts counts;
    counts.edges = stickers.graph.edge_count();
    for (std::uint32_t a = 0; a < stickers.z.size(); ++a) {
        counts.o_motifs += stickers.z[a] != 0 ? 1 : 0;
        for (const std::uint32_t b : stickers.graph.partners(a)) {
            if (b != stickers::kNoMotif && b > a && stickers.z[a] != 0 && stickers.z[b] != 0) {
                ++counts.oo_edges;
            }
        }
    }
    return counts;
}

struct ThermoRow {
    std::uint64_t step = 0;
    double time = 0.0;
    double temperature = 0.0;
    double kinetic = 0.0;
    forces::EnergyTerms potential{};
    double bath = 0.0;
    std::array<double, 3> momentum{};
    GraphCounts graph{};
    stickers::ReactionCounts reactions{};

    [[nodiscard]] double conserved() const noexcept { return kinetic + potential.total() + bath; }
};

// The columns of energy.mnm: those of thermo.csv in earlier versions, counts as u64, plus refused.
std::vector<io::Column> energy_columns() {
    using enum io::ColumnType;
    return {{"step", kU64},  {"time", kF64},     {"temperature", kF64}, {"kinetic", kF64},  {"wca", kF64},
            {"fene", kF64},  {"bend", kF64},     {"sticker", kF64},     {"potential", kF64}, {"bath", kF64},
            {"conserved", kF64}, {"px", kF64},   {"py", kF64},          {"pz", kF64},       {"edges", kU64},
            {"oo_edges", kU64},  {"o_motifs", kU64}, {"links", kU64},   {"unlinks", kU64},  {"to_o", kU64},
            {"to_d", kU64},  {"refused", kU64}};
}

std::vector<std::uint64_t> row_values(const ThermoRow& row) {
    const auto bits = [](double value) { return std::bit_cast<std::uint64_t>(value); };
    return {row.step,
            bits(row.time),
            bits(row.temperature),
            bits(row.kinetic),
            bits(row.potential.wca),
            bits(row.potential.fene),
            bits(row.potential.bend),
            bits(row.potential.sticker),
            bits(row.potential.total()),
            bits(row.bath),
            bits(row.conserved()),
            bits(row.momentum[0]),
            bits(row.momentum[1]),
            bits(row.momentum[2]),
            row.graph.edges,
            row.graph.oo_edges,
            row.graph.o_motifs,
            row.reactions.links,
            row.reactions.unlinks,
            row.reactions.to_o,
            row.reactions.to_d,
            row.reactions.refused};
}

// A new run refuses to start over the files of another.
void refuse_existing_run(const std::filesystem::path& out) {
    for (const std::string_view name : {kTrajectoryFile, kEventsFile, kEnergyFile, kStressFile, io::kCheckpointName,
                                        io::kPreviousCheckpointName, io::kTemporaryCheckpointName}) {
        if (std::filesystem::exists(out / name)) {
            throw std::runtime_error(std::format(
                "{} already holds a run ({}): add -continue to go on with it, or choose another -out", out.string(),
                name));
        }
    }
}

// arg.in lines a continued run may change: the step it ends at, the machine options, and the options of
// the start, which only mattered when the run started.
bool may_change_on_continue(std::string_view line) {
    for (const std::string_view prefix :
         {"-steps=", "-threads=", "-simd=", "-from=", "-start=", "-jitter=", "-start-motifs=", "-slab-density="}) {
        if (line.starts_with(prefix)) {
            return true;
        }
    }
    return line.empty() || line.starts_with('#');
}

std::vector<std::string> fixed_option_lines(std::string_view text) {
    std::vector<std::string> lines;
    while (!text.empty()) {
        const std::size_t newline = text.find('\n');
        std::string_view line = text.substr(0, newline);
        text = newline == std::string_view::npos ? std::string_view{} : text.substr(newline + 1);
        if (!line.empty() && line.back() == '\r') {
            line.remove_suffix(1);
        }
        if (!may_change_on_continue(line)) {
            lines.emplace_back(line);
        }
    }
    return lines;
}

// A run goes on only with the options it started with, apart from may_change_on_continue().
void require_same_options(std::string_view started_with, std::string_view now) {
    const std::vector<std::string> before = fixed_option_lines(started_with);
    const std::vector<std::string> after = fixed_option_lines(now);
    std::string differences;
    for (const std::string& line : after) {
        if (std::find(before.begin(), before.end(), line) == before.end()) {
            differences += std::format("\n  now {}", line);
        }
    }
    for (const std::string& line : before) {
        if (std::find(after.begin(), after.end(), line) == after.end()) {
            differences += std::format("\n  was {}", line);
        }
    }
    if (!differences.empty()) {
        throw std::runtime_error("-continue needs the options the run started with:" + differences);
    }
}

core::State list_reference_of(const forces::NeighborList& list) {
    core::State reference;
    reference.box = list.reference_box();
    reference.resize(list.reference_x().size());
    std::copy(list.reference_x().begin(), list.reference_x().end(), reference.x.begin());
    std::copy(list.reference_y().begin(), list.reference_y().end(), reference.y.begin());
    std::copy(list.reference_z().begin(), list.reference_z().end(), reference.z.begin());
    return reference;
}

struct Resumed {
    std::filesystem::path path;
    io::Checkpoint checkpoint;
};

// The newest checkpoint in `out` whose streams still reach its marks; an older one is used when a newer one
// is damaged or its streams are short (a crash of the node between the writes).
Resumed pick_checkpoint(const std::filesystem::path& out, const RunOutput::Streams& streams, std::string_view arg_file,
                        RunLog& log) {
    std::vector<std::string> problems;
    for (auto& [path, checkpoint] : io::readable_checkpoints(out, problems)) {
        require_same_options(io::payload_arg_in(checkpoint.file_text), arg_file);
        try {
            for (const std::string& name : RunOutput::file_names(streams)) {
                const auto found = std::find_if(checkpoint.streams.begin(), checkpoint.streams.end(),
                                                [&name](const auto& stream) { return stream.first == name; });
                if (found == checkpoint.streams.end()) {
                    throw io::FormatError(std::format("{} has no mark for {}", path.string(), name));
                }
                io::check_mark(out / name, found->second);
            }
        } catch (const io::FormatError& error) {
            problems.emplace_back(error.what());
            continue;
        }
        for (const std::string& problem : problems) {
            log.line(std::format("# skipped a newer checkpoint: {}", problem));
        }
        return {path, std::move(checkpoint)};
    }
    std::string why;
    for (const std::string& problem : problems) {
        why += "\n  " + problem;
    }
    throw std::runtime_error(
        std::format("no usable checkpoint in {}{}", out.string(), why.empty() ? std::string(" (none found)") : ":" + why));
}

}  // namespace

int run_md(const cli::Options& options) {
    const std::filesystem::path out(options.out_dir);
    std::filesystem::create_directories(out);
    const io::DirectoryLock lock(out);
    if (!options.continue_run) {
        refuse_existing_run(out);
    }
    RunLog log(out / "mnemo.log", options.quiet);

    const simd::Isa isa = simd::resolve_isa(options.simd, simd::detect_cpu_features());
    const std::string kernel(simd::isa_name(isa));
    const cli::SystemOptions& system = options.system;
    const md::IntegratorParams& params = options.integrator;
    const model::Topology topology = model::make_uniform_topology(
        system.chains, model::ChainSpec{system.beads_per_chain, system.motifs_per_chain, system.motif_length});
    exec::Executor executor(options.threads);
    const double list_cutoff = params.thermostat == md::Thermostat::kDpd ? params.dpd_cutoff : 0.0;
    forces::ForceField field(topology, options.force_field, isa, list_cutoff);
    std::unique_ptr<stickers::StickerModel> sticker_model;
    if (options.stickers.enabled) {
        sticker_model = std::make_unique<stickers::StickerModel>(topology, options.stickers, options.force_field.bend);
    }
    if (!options.forbid_links.empty()) {
        const io::Checkpoint barred = io::read_checkpoint(options.forbid_links);
        if (!io::same_topology(barred.topology, topology)) {
            throw std::runtime_error(std::format("{} holds another topology than this run", options.forbid_links));
        }
        sticker_model->forbid_links(barred.stickers.graph);
        log.line(std::format("# the {} pairs linked in {} may not link again once broken",
                             barred.stickers.graph.edge_count(), options.forbid_links));
    }
    if (!options.only_links.empty()) {
        const io::Checkpoint allowed = io::read_checkpoint(options.only_links);
        if (!io::same_topology(allowed.topology, topology)) {
            throw std::runtime_error(std::format("{} holds another topology than this run", options.only_links));
        }
        sticker_model->only_links(allowed.stickers.graph);
        log.line(std::format("# motifs linked in {} may link only as in its {} pairs",
                             options.only_links, allowed.stickers.graph.edge_count()));
    }
    md::Integrator integrator(field, params, options.seed, sticker_model.get());
    std::vector<stickers::ReactionEvent> new_events;
    integrator.set_event_log(&new_events);
    // With stress output, the DPD impulses of the steps since the last stress row (docs/stress.md).
    const bool stress_output = options.stress_every > 0;
    stress::ImpulseSum impulses;
    if (stress_output) {
        integrator.set_impulse_sum(&impulses);
    }

    const std::string arg_file = cli::format_arg_file(options);
    const RunOutput::Streams streams{
        options.traj_every > 0, sticker_model != nullptr,
        io::FrameOptions{options.traj_quantum, options.traj_velocities, options.velocity_quantum},
        energy_columns().size(), stress_output ? stress::stress_columns().size() : 0};

    // Where the run starts: a new start (-start), a checkpoint of another run (-from), or its own (-continue).
    // The last two must hold the box the options give.
    core::State state;
    stickers::StickerState sticker_state = stickers::make_sticker_state(topology.motif_count());
    std::uint64_t run_start_step = 0;
    double run_start_time = 0.0;
    std::string reason = "new";
    std::optional<Resumed> resumed;
    std::optional<LongestBonds> strained;  // after the step strain of a -from run that has one
    if (options.continue_run) {
        resumed = pick_checkpoint(out, streams, arg_file, log);
        const io::Checkpoint& checkpoint = resumed->checkpoint;
        // A branch with a step strain goes on in its strained box; the strain is not applied again.
        require_run_box(checkpoint.state.box, topology.bead_count(), system, resumed->path.string(), options.strain);
        state = checkpoint.state;
        sticker_state = checkpoint.stickers;
        run_start_step = checkpoint.run_start_step;
        run_start_time = checkpoint.run_start_time;
        field.restore_neighbor_list(checkpoint.list_reference);
        integrator.restore(checkpoint.step, checkpoint.bath_energy, checkpoint.reaction_energy, checkpoint.counts);
        if (stress_output) {
            if (!checkpoint.impulses) {
                throw std::runtime_error(std::format("{} holds no DPD impulse sum for the stress rows",
                                                     resumed->path.string()));
            }
            impulses = *checkpoint.impulses;
        }
        reason = "continue";
    } else if (!options.from.empty()) {
        const io::Checkpoint origin = io::read_checkpoint(options.from);
        if (!io::same_topology(origin.topology, topology)) {
            throw std::runtime_error(std::format("{} holds another topology: -chains, -beads-per-chain, "
                                                 "-motifs-per-chain and -motif-length must match it",
                                                 options.from));
        }
        require_run_box(origin.state.box, topology.bead_count(), system, options.from);
        state = origin.state;
        sticker_state = origin.stickers;
        run_start_step = origin.step;
        run_start_time = origin.time;
        integrator.restore(origin.step, 0.0, 0.0, {});
        reason = "from";
        if (options.strain.active()) {
            // The step strain, before the forces of the first step are computed (docs/stress.md, "Step strain").
            md::apply_step_strain(state, options.strain);
            strained = longest_bonds(topology, state, options.stickers.enabled ? &sticker_state.graph : nullptr);
            require_strained_bonds_fit(*strained, options.force_field.fene.r0, options.stickers.link_r0,
                                       options.stickers.enabled);
        }
    } else {
        state = start_state(topology, system, options.seed);
        md::assign_maxwell_boltzmann(state, params.mass, params.kt, options.seed);
        std::fill(sticker_state.z.begin(), sticker_state.z.end(), system.start_motif_state);
    }

    std::optional<core::State> stored_forces;
    if (resumed) {
        stored_forces = state;
    }
    const forces::EnergyTerms start_energy = integrator.prime(state, sticker_state, executor);
    if (resumed && (state.fx != stored_forces->fx || state.fy != stored_forces->fy || state.fz != stored_forces->fz)) {
        const std::string then = io::field_value(resumed->checkpoint.file_text, "kernel");
        if (then == kernel) {
            throw std::runtime_error(std::format("{} does not reproduce its own forces with the {} kernels, so the "
                                                 "run cannot go on as it would have",
                                                 resumed->path.string(), kernel));
        }
        log.line(std::format("# note: the run used the {} kernels and goes on with {}; forces differ in the last "
                             "bits, so from here it is not the run it would have been",
                             then, kernel));
    }

    const std::uint64_t start_step = integrator.steps_done();
    const std::uint64_t end_step = run_start_step + options.steps;
    if (resumed && end_step <= start_step) {
        log.line(std::format("# the run is at step {} already, at or past step {} where -steps ends it; raise "
                             "-steps to go on",
                             start_step, end_step));
        return 0;
    }
    const auto time_at = [&](std::uint64_t step) {
        return run_start_time + static_cast<double>(step - run_start_step) * params.dt;
    };

    std::ofstream(out / "arg.in") << arg_file;
    const auto file_fields = [&](std::string_view role) {
        io::Fields fields{{"format", std::string(io::kFormatName)},
                          {"version", std::string(io::kFormatVersion)},
                          {"role", std::string(role)},
                          {"mnemo", std::string(kVersion)},
                          {"run_start_step", std::to_string(run_start_step)},
                          {"run_start_time", std::format("{:.17g}", run_start_time)}};
        if (reason == "from") {
            fields.emplace_back("origin", options.from);
            fields.emplace_back("origin_step", std::to_string(run_start_step));
        }
        return fields;
    };
    const io::Fields segment{{"step", std::to_string(start_step)},
                             {"time", std::format("{:.17g}", time_at(start_step))},
                             {"reason", reason},
                             {"kernel", kernel},
                             {"threads", std::to_string(executor.size())},
                             {"mnemo", std::string(kVersion)}};
    std::optional<RunOutput> output;
    if (resumed) {
        output.emplace(RunOutput::resume(out, topology, streams, resumed->checkpoint.streams, segment, start_step,
                                         sticker_state));
    } else {
        RunOutput::Headers headers{file_fields("traj"), file_fields("events"), file_fields("energy"), arg_file, {}};
        headers.trajectory.emplace_back("quantum", std::format("{:.17g}", options.traj_quantum));
        headers.trajectory.emplace_back("velocities", options.traj_velocities ? "on" : "off");
        if (options.traj_velocities) {
            headers.trajectory.emplace_back("velocity_quantum", std::format("{:.17g}", options.velocity_quantum));
        }
        headers.energy.emplace_back("columns", io::columns_text(energy_columns()));
        if (stress_output) {
            headers.stress = file_fields("stress");
            headers.stress.emplace_back("columns", io::columns_text(stress::stress_columns()));
            headers.stress.emplace_back("volume", std::format("{:.17g}", state.box.volume()));
            headers.stress.emplace_back("kt", std::format("{:.17g}", params.kt));
        }
        output.emplace(RunOutput::create(out, topology, streams, headers, segment, start_step, sticker_state));
    }

    const std::size_t beads = state.size();
    const std::size_t dof = degrees_of_freedom(beads, params.thermostat);
    const auto make_row = [&](const forces::EnergyTerms& potential) {
        ThermoRow row;
        row.step = integrator.steps_done();
        row.time = time_at(row.step);
        row.kinetic = md::kinetic_energy(state, params.mass);
        row.temperature = md::kinetic_temperature(row.kinetic, dof);
        row.potential = potential;
        row.bath = integrator.bath_energy();
        row.momentum = md::total_momentum(state, params.mass);
        row.graph = count_graph(sticker_state);
        row.reactions = integrator.reaction_counts();
        return row;
    };
    const stickers::StickerState* frame_graph = sticker_model ? &sticker_state : nullptr;
    const auto write_checkpoint = [&](std::uint64_t step) {
        io::Checkpoint checkpoint;
        const io::Bytes file_text = io::text_payload({{"format", std::string(io::kFormatName)},
                                                      {"version", std::string(io::kFormatVersion)},
                                                      {"role", "checkpoint"},
                                                      {"mnemo", std::string(kVersion)},
                                                      {"kernel", kernel}},
                                                     arg_file);
        checkpoint.file_text.assign(file_text.begin(), file_text.end());
        checkpoint.topology = topology;
        checkpoint.step = step;
        checkpoint.time = time_at(step);
        checkpoint.run_start_step = run_start_step;
        checkpoint.run_start_time = run_start_time;
        checkpoint.state = state;
        checkpoint.list_reference = list_reference_of(field.neighbor_list());
        checkpoint.stickers = sticker_state;
        checkpoint.bath_energy = integrator.bath_energy();
        checkpoint.reaction_energy = integrator.reaction_energy();
        checkpoint.counts = integrator.reaction_counts();
        checkpoint.streams = output->marks();
        if (stress_output) {
            checkpoint.impulses = impulses;
        }
        io::write_checkpoint(out, checkpoint);
    };
    // A stress row: the pressure tensor of the state after `step`, its DPD part averaged over the steps since
    // the previous row, whose impulses then start again from zero.
    double pressure_sum = 0.0;
    std::size_t pressure_rows = 0;
    const auto add_stress_row = [&](std::uint64_t step) {
        const stress::PressureParts parts = stress::measure_pressure(
            topology, field, sticker_model.get(), state, sticker_state, params.mass, params.dt, impulses, executor);
        const stress::Tensor total = parts.total();
        pressure_sum += (total(0, 0) + total(1, 1) + total(2, 2)) / 3.0;
        ++pressure_rows;
        output->add_stress_row(step, stress::stress_row(step, time_at(step), parts));
        impulses = {};
    };

    log.line(std::string_view(arg_file).substr(0, arg_file.size() - 1));
    log.line(std::format("# {} segment at step {} (time {:.6g}); {} beads, {} motifs in a box of {:.4f} x {:.4f} x "
                         "{:.4f}; simd {}; {} thread(s); thermostat {}; stickers {}",
                         reason, start_step, time_at(start_step), beads, topology.motif_count(), state.box.lx,
                         state.box.ly, state.box.lz, kernel, executor.size(), md::thermostat_name(params.thermostat),
                         options.stickers.enabled ? "on" : "off"));
    if (strained) {
        log.line(std::format("# step strain: Hencky {} along {} (box and positions times F, velocities times F^-T); "
                             "longest FENE bond {:.6g} (R0 {}), longest sticker tether {:.6g} (R_link {})",
                             options.strain.hencky, "xyz"[options.strain.axis], strained->fene,
                             options.force_field.fene.r0, strained->tether, options.stickers.link_r0));
    }
    log.line(std::format("{:>10} {:>10} {:>10} {:>13} {:>13} {:>13} {:>7} {:>8}", "step", "time", "T",
                         "potential/N", "bath/N", "conserved/N", "edges", "O frac"));
    const auto per_bead = static_cast<double>(beads);
    const auto report = [&](const ThermoRow& row) {
        log.line(std::format("{:>10} {:>10.3f} {:>10.5f} {:>13.7f} {:>13.7f} {:>13.7f} {:>7} {:>8.4f}", row.step,
                             row.time, row.temperature, row.potential.total() / per_bead, row.bath / per_bead,
                             row.conserved() / per_bead, row.graph.edges,
                             static_cast<double>(row.graph.o_motifs) / static_cast<double>(topology.motif_count())));
    };

    const ThermoRow first = make_row(start_energy);
    report(first);
    if (!resumed) {
        output->add_row(start_step, row_values(first));
        output->write_frame(state, frame_graph, start_step, time_at(start_step));
        if (stress_output) {
            add_stress_row(start_step);
        }
    }
    const std::size_t builds_before = field.neighbor_list().build_count();
    const auto begin = std::chrono::steady_clock::now();
    const auto elapsed = [&begin] { return std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count(); };
    // -max-hours: once that much wall time has passed, the run stops after the current step with a checkpoint, so
    // that a job with a time limit ends cleanly and -continue goes on from there bit for bit.
    const double max_seconds = 3600.0 * options.max_hours;
    std::uint64_t last_step = end_step;
    ThermoRow last = first;
    for (std::uint64_t step = start_step + 1; step <= end_step; ++step) {
        const forces::EnergyTerms potential = integrator.step(state, sticker_state, executor);
        output->add_events(new_events);
        new_events.clear();
        const std::uint64_t since_start = step - run_start_step;
        if (since_start % options.thermo_every == 0) {
            last = make_row(potential);
            output->add_row(step, row_values(last));
            report(last);
        }
        if (stress_output && since_start % options.stress_every == 0) {
            add_stress_row(step);
        }
        if (options.traj_every > 0 && since_start % options.traj_every == 0) {
            output->write_frame(state, frame_graph, step, time_at(step));
        }
        if (options.checkpoint_every > 0 && since_start % options.checkpoint_every == 0) {
            write_checkpoint(step);
        }
        if (max_seconds > 0.0 && step < end_step && elapsed() >= max_seconds) {
            last_step = step;
            break;
        }
    }
    if (options.checkpoint_every == 0 || (last_step - run_start_step) % options.checkpoint_every != 0 ||
        last_step == start_step) {
        write_checkpoint(last_step);
    }
    const double seconds = elapsed();

    const auto steps = static_cast<double>(std::max<std::uint64_t>(last_step - start_step, 1));
    log.line(std::format("# {} steps in {:.3f} s: {:.1f} ns per bead and step, {:.3g} tau0 per day on {} thread(s)",
                         last_step - start_step, seconds, 1e9 * seconds / (steps * per_bead),
                         86400.0 * steps * params.dt / std::max(seconds, 1e-12), executor.size()));
    const stickers::ReactionCounts& reactions = integrator.reaction_counts();
    log.line(std::format("# reactions: {} links, {} unlinks, {} D->O, {} O->D, {} refused; their dH summed to {:.6g}",
                         reactions.links, reactions.unlinks, reactions.to_o, reactions.to_d, reactions.refused,
                         integrator.reaction_energy()));
    log.line(std::format("# neighbour list rebuilt {} times; conserved energy moved {:.3e} per bead; checkpoint at "
                         "step {}",
                         field.neighbor_list().build_count() - builds_before,
                         (last.conserved() - first.conserved()) / per_bead, last_step));
    if (pressure_rows > 0) {
        log.line(std::format("# stress.mnm: {} rows in this segment, mean pressure {:.6g}", pressure_rows,
                             pressure_sum / static_cast<double>(pressure_rows)));
    }
    if (last_step < end_step) {
        log.line(std::format("# stopped at step {} after {:.3g} h of wall time (-max-hours); -continue goes on to "
                             "step {}",
                             last_step, seconds / 3600.0, end_step));
        return kExitTimeLimit;
    }
    return 0;
}

}  // namespace mnemo::app

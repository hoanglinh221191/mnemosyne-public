// -analyze: the observables of plan v02, section 7, from a run directory, as CSV files in -out:
//   msd_two_time.csv     MSD(t_w, t) of beads and chain centres from each age t_w (-ages)
//   msd.csv              the same averaged over up to -msd-origins evenly spaced origins (stationary estimate)
//   bond_survival.csv    Kaplan-Meier survival of the bonds made during the run (lifetimes, censoring)
//   bond_memory.csv      continuous survival and occupancy of the bonds present at each age
//   order.csv            per frame: s, O ladders (length, straightness, chains, blocked ends), Q and baselines
//   ladder_lengths.csv   per frame: open ladders and rings by number of motifs
//   phase_densities.csv  per frame: slab centre, dense and dilute densities, equimolar thickness
//   density_profile.csv  the density profile along z from the slab centre, averaged over -frames
//   network.csv          per frame: edges, free sticker slots (P_u) overall and in the dense and dilute windows
//   overlap_two_time.csv overlap and pair MSD of pair distances from each age, at log-spaced lags
//   overlap_ages.csv     per age: tau_c where the overlap reaches 1/e, P_u, and tau_c P_u
//   clusters.csv         per frame: the largest cluster of aligned O motifs and the null of shuffled directions
//   cluster_list.csv     per frame: every aligned cluster of two or more O motifs (analyze_order.cpp)
//   order_event.csv      T_order or the censoring time from the quench, with -order-size
//   components.csv       with -order-object component, per frame: the O-O components, the largest, its Pbar2 and
//                        null (analyze_components.cpp); then order_event.csv is that of the components
//   component_list.csv   with -order-object component, per frame: every O-O component of two or more motifs
//   stress_acf.csv       G(t) of a stationary stretch of stress.mnm, when the run wrote one (analyze_stress.cpp)
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

#include "analysis/bonds.hpp"
#include "analysis/msd.hpp"
#include "analysis/network.hpp"
#include "analysis/order.hpp"
#include "analysis/overlap.hpp"
#include "analysis/run_reader.hpp"
#include "app/analyze_components.hpp"
#include "app/analyze_density.hpp"
#include "app/analyze_order.hpp"
#include "app/analyze_stress.hpp"
#include "app/commands.hpp"
#include "app/frame_range.hpp"
#include "core/output.hpp"
#include "exec/executor.hpp"
#include "io/checkpoint.hpp"

namespace mnemo::app {
namespace {

std::ofstream open_csv(const std::filesystem::path& path, std::string_view header) {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error(std::format("cannot write {}", path.string()));
    }
    out << header << '\n';
    return out;
}

// Frames 0, 1, 2, 4, 8, ...: ages spread evenly in log t_w, the usual choice for aging.
std::vector<std::size_t> log_spaced(std::size_t count) {
    std::vector<std::size_t> indices;
    if (count > 0) {
        indices.push_back(0);
    }
    for (std::size_t index = 1; index < count; index *= 2) {
        indices.push_back(index);
    }
    return indices;
}

std::vector<std::size_t> evenly_spaced(std::size_t count, std::size_t wanted) {
    std::vector<std::size_t> indices;
    const std::size_t stride = std::max<std::size_t>(1, (count + wanted - 1) / std::max<std::size_t>(wanted, 1));
    for (std::size_t index = 0; index < count; index += stride) {
        indices.push_back(index);
    }
    return indices;
}

// 1, 2, 3, 5, 7, 10, 20, 30, 50, 70, 100, ... up to `largest`.
std::vector<std::uint64_t> lag_steps(std::uint64_t largest) {
    std::vector<std::uint64_t> lags;
    for (std::uint64_t decade = 1; decade <= largest && decade <= std::uint64_t{1} << 60U; decade *= 10) {
        for (const std::uint64_t factor : {1U, 2U, 3U, 5U, 7U}) {
            if (decade * factor <= largest) {
                lags.push_back(decade * factor);
            }
        }
    }
    return lags;
}

std::string number(double value) { return std::isnan(value) ? std::string("nan") : std::format("{:.10g}", value); }

// tau_c for the summary line: the time, or the bound the lags give.
std::string crossing_text(const analysis::Crossing& crossing, const std::vector<double>& lags) {
    switch (crossing.status) {
    case analysis::Crossing::Status::kFound:
        return std::format("{:.4g}", crossing.tau);
    case analysis::Crossing::Status::kBeyondLastLag:
        return std::format("> {:.4g}", lags.back());
    case analysis::Crossing::Status::kBeforeFirstLag:
        return std::format("< {:.4g}", lags.front());
    case analysis::Crossing::Status::kNoData:
        break;
    }
    return "n/a";
}

}  // namespace

int run_analyze(const cli::Options& options) {
    const std::filesystem::path dir(options.analyze_dir);
    const std::filesystem::path out(options.out_dir);
    std::filesystem::create_directories(out);
    // A run without frames may still have stress rows to analyse.
    const std::string stress_summary = analyze_stress(dir, out, options);
    if (!stress_summary.empty() && !std::filesystem::exists(dir / "traj.mnm")) {
        if (!options.quiet) {
            print_line("{}", stress_summary);
        }
        return 0;
    }
    const std::filesystem::path traj = dir / "traj.mnm";
    const std::vector<std::uint64_t> steps = analysis::frame_steps(traj);
    if (steps.empty()) {
        throw std::runtime_error(std::format("{} holds no intact frame", traj.string()));
    }
    const std::vector<std::size_t> ages =
        options.ages.empty() ? log_spaced(steps.size()) : indices_in(parse_frame_range(options.ages, "-ages"), steps.size());

    // Frames: MSD from the ages and from evenly spaced origins, the overlap of pair distances from the ages at
    // log-spaced lags, and the order and sticker slots of every frame.
    analysis::FrameStream frames(traj);
    const analysis::RunInfo& info = frames.info();
    analysis::MsdFromOrigins two_time(info.topology, ages);
    analysis::MsdFromOrigins stationary(info.topology, evenly_spaced(steps.size(), options.msd_origins));
    exec::Executor executor(options.threads);
    std::vector<std::size_t> overlap_lags;
    for (const std::uint64_t lag : lag_steps(steps.size() - 1)) {
        overlap_lags.push_back(static_cast<std::size_t>(lag));
    }
    const double overlap_threshold = info.options.force_field.wca.sigma;
    analysis::OverlapFromAges overlap(info.topology, ages, overlap_lags, overlap_threshold, executor);
    std::ofstream network = open_csv(out / "network.csv", "step,time,edges,free_slots,unbound,one_partner,"
                                                          "two_partners,dense_free_slots,dilute_free_slots");
    std::vector<analysis::NetworkRow> network_rows;
    std::vector<std::uint8_t> windows;
    analysis::IsotropicBaseline baseline;
    std::ofstream order = open_csv(out / "order.csv",
                                   "step,time,o_motifs,s,oo_edges,singlets,ladders,rings,mean_length,max_length,"
                                   "straightness,chains_per_ladder,blocked_ends,free_ends,lambda_global,"
                                   "lambda_global_baseline,lambda_local,lambda_local_baseline,local_o_count,"
                                   "lambda_all,lambda_all_baseline");
    std::ofstream ladder_lengths = open_csv(out / "ladder_lengths.csv", "step,length,ladders,rings");
    DensityTables density(out, info.topology, options, steps.size());
    OrderTables order_events(out, info, options);
    std::optional<ComponentTables> components;
    if (options.order_object == cli::OrderObject::kComponent) {
        components.emplace(out, info, options);
    }
    std::size_t index = 0;
    std::optional<analysis::OrderRow> last_order;
    while (const std::optional<io::Frame> frame = frames.next()) {
        two_time.add(index, *frame);
        stationary.add(index, *frame);
        const analysis::PhaseRow phase = density.add(index, *frame, &windows);
        // The windows mean something only where the frame holds a slab (docs/analysis.md, thickness).
        const std::span<const std::uint8_t> slab =
            std::isnan(phase.thickness) ? std::span<const std::uint8_t>() : std::span<const std::uint8_t>(windows);
        overlap.add(index, *frame, slab);
        {
            const analysis::NetworkRow row = analysis::network_of_frame(info.topology, *frame, slab);
            network << std::format("{},{},{},{},{},{},{},{},{}\n", row.step, number(row.time), row.edges,
                                   number(row.free_slots), number(row.unbound), number(row.one_partner),
                                   number(row.two_partners), number(row.dense_free_slots),
                                   number(row.dilute_free_slots));
            network_rows.push_back(row);
        }
        {
            analysis::LadderLengths lengths;
            const analysis::OrderRow row = analysis::order_of_frame(info.topology, *frame, options.order_radius,
                                                                    baseline, &lengths);
            order << std::format("{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}\n", row.step,
                                 number(row.time), row.o_motifs, number(row.s), row.oo_edges, row.singlets,
                                 row.ladders, row.rings, number(row.mean_length), row.max_length,
                                 number(row.straightness), number(row.chains_per_ladder), row.blocked_ends,
                                 row.free_ends, number(row.lambda_global), number(row.lambda_global_baseline),
                                 number(row.lambda_local), number(row.lambda_local_baseline),
                                 number(row.local_o_count), number(row.lambda_all), number(row.lambda_all_baseline));
            for (std::size_t n = 1; n < std::max(lengths.open.size(), lengths.rings.size()); ++n) {
                const std::size_t open = n < lengths.open.size() ? lengths.open[n] : 0;
                const std::size_t rings = n < lengths.rings.size() ? lengths.rings[n] : 0;
                if (open + rings > 0) {
                    ladder_lengths << std::format("{},{},{},{}\n", row.step, n, open, rings);
                }
            }
            last_order = row;
        }
        order_events.add(*frame);
        if (components) {
            components->add(*frame);
        }
        ++index;
    }
    const std::string density_summary = density.finish();
    const std::string order_event_summary = order_events.finish();
    const std::string component_summary = components ? components->finish() : std::string();
    std::ofstream msd_two_time = open_csv(out / "msd_two_time.csv",
                                          "age_step,age_time,step,time,lag_time,msd_beads,msd_chains");
    for (const analysis::MsdFromOrigins::Row& row : two_time.rows()) {
        msd_two_time << std::format("{},{},{},{},{},{},{}\n", row.origin_step, number(row.origin_time), row.step,
                                    number(row.time), number(row.time - row.origin_time), number(row.msd.beads),
                                    number(row.msd.chains));
    }
    std::ofstream msd = open_csv(out / "msd.csv", "lag_steps,lag_time,origins,msd_beads,msd_chains");
    const std::vector<analysis::LagRow> averaged = analysis::average_by_lag(stationary.rows());
    for (const analysis::LagRow& row : averaged) {
        msd << std::format("{},{},{},{},{}\n", row.lag_steps, number(row.lag_time), row.origins,
                           number(row.msd.beads), number(row.msd.chains));
    }

    // Overlap of pair distances: every comparison, then per age the time it takes to reach 1/e, set against the
    // free sticker slots at that age (tau_c P_u is constant in the trap model of aging, docs/analysis.md).
    std::ofstream overlap_two_time =
        open_csv(out / "overlap_two_time.csv",
                 "age_step,age_time,step,time,lag_time,pairs,overlap,pair_msd,dense_pairs,dense_overlap,dense_pair_msd");
    for (const analysis::OverlapFromAges::Row& row : overlap.rows()) {
        overlap_two_time << std::format("{},{},{},{},{},{},{},{},{},{},{}\n", row.origin_step,
                                        number(row.origin_time), row.step, number(row.time),
                                        number(row.time - row.origin_time), row.pairs, number(row.overlap),
                                        number(row.pair_msd), row.dense_pairs, number(row.dense_overlap),
                                        number(row.dense_pair_msd));
    }
    std::ofstream overlap_ages = open_csv(out / "overlap_ages.csv",
                                          "age_step,age_time,free_slots,dense_free_slots,tau_c,tau_c_status,"
                                          "dense_tau_c,dense_tau_c_status,tau_c_free_slots,dense_tau_c_free_slots");
    std::string overlap_summary;
    for (const std::size_t age : ages) {
        if (age >= network_rows.size()) {
            continue;  // the frames stopped before this age
        }
        std::vector<double> lags;
        std::vector<double> all;
        std::vector<double> dense;
        for (const analysis::OverlapFromAges::Row& row : overlap.rows()) {
            if (row.origin_step == steps[age]) {
                lags.push_back(row.time - row.origin_time);
                all.push_back(row.overlap);
                dense.push_back(row.dense_overlap);
            }
        }
        const analysis::Crossing tau = analysis::relaxation_time(lags, all);
        const analysis::Crossing dense_tau = analysis::relaxation_time(lags, dense);
        const analysis::NetworkRow& slots = network_rows[age];
        overlap_ages << std::format("{},{},{},{},{},{},{},{},{},{}\n", slots.step, number(slots.time),
                                    number(slots.free_slots), number(slots.dense_free_slots), number(tau.tau),
                                    analysis::status_name(tau.status), number(dense_tau.tau),
                                    analysis::status_name(dense_tau.status), number(tau.tau * slots.free_slots),
                                    number(dense_tau.tau * slots.dense_free_slots));
        if (!lags.empty()) {
            overlap_summary += std::format("\n    t_w {:.6g}: tau_c {}, P_u {:.4g}", slots.time, crossing_text(tau, lags),
                                           slots.free_slots);
            if (dense_tau.status != analysis::Crossing::Status::kNoData) {
                overlap_summary += std::format("; slab core: tau_c {}, P_u {:.4g}", crossing_text(dense_tau, lags),
                                               slots.dense_free_slots);
            }
        }
    }

    // Bonds, from the reaction log.
    std::optional<analysis::BondAnalysis::Summary> bond_summary;
    const std::filesystem::path events = dir / "events.mnm";
    if (std::filesystem::exists(events)) {
        std::uint64_t end_step = steps.back();
        if (std::filesystem::exists(dir / io::kCheckpointName)) {
            end_step = std::max(end_step, io::read_checkpoint(dir / io::kCheckpointName).step);
        }
        std::vector<std::uint64_t> age_steps;
        for (const std::size_t age : ages) {
            age_steps.push_back(steps[age]);
        }
        analysis::BondAnalysis bonds(info.topology.motif_count(), age_steps,
                                     lag_steps(end_step - std::min(end_step, steps.front())));
        std::uint64_t last_event = 0;
        std::string stop;
        const analysis::RunInfo event_info = analysis::replay_events(
            events, [&](std::uint64_t step, const io::GraphSnapshot& graph) { bonds.graph(step, graph); },
            [&](const stickers::ReactionEvent& event) {
                bonds.event(event);
                last_event = event.step;
            },
            stop);
        bonds.finish(std::max(end_step, last_event));
        std::ofstream survival = open_csv(out / "bond_survival.csv", "lifetime_steps,lifetime_time,at_risk,ended,survival");
        const double dt = event_info.options.integrator.dt;
        for (const analysis::BondAnalysis::SurvivalRow& row : bonds.survival()) {
            survival << std::format("{},{},{},{},{}\n", row.lifetime, number(static_cast<double>(row.lifetime) * dt),
                                    row.at_risk, row.ended, number(row.survival));
        }
        std::ofstream memory =
            open_csv(out / "bond_memory.csv", "age_step,age_time,lag_steps,lag_time,bonds,continuous,occupancy");
        for (const analysis::BondAnalysis::MemoryRow& row : bonds.memory()) {
            memory << std::format("{},{},{},{},{},{},{}\n", row.age, number(event_info.time_at(row.age)), row.lag,
                                  number(static_cast<double>(row.lag) * dt), row.bonds, number(row.continuous),
                                  number(row.occupancy));
        }
        bond_summary = bonds.summary();
        if (!stop.empty() && !options.quiet) {
            print_line("# events read up to {}", stop);
        }
    }

    if (!options.quiet) {
        const double dt = info.options.integrator.dt;
        print_line("{} frames (steps {}..{}); {} ages; MSD to {}; order and ladders per frame",
                   steps.size(), steps.front(), steps.back(), ages.size(), out.string());
        if (!averaged.empty()) {
            const analysis::LagRow& longest = averaged.back();
            print_line("  MSD over {:.6g} tau0: beads {:.6g}, chain centres {:.6g} sigma^2 ({} origins)",
                       longest.lag_time, longest.msd.beads, longest.msd.chains, longest.origins);
        }
        if (bond_summary) {
            print_line("  bonds: {} links, {} unlinks; lifetimes of {} ended and {} censored bonds ({} present at the "
                       "start left out): mean of the ended {:.6g} tau0, Kaplan-Meier restricted mean {:.6g} tau0",
                       bond_summary->links, bond_summary->unlinks, bond_summary->completed, bond_summary->censored,
                       bond_summary->initial, bond_summary->mean_completed * dt, bond_summary->restricted_mean * dt);
        }
        if (last_order) {
            print_line("  last frame: s {:.4g}, {} O ladders (mean length {:.4g}, longest {}), {} rings, Q {:.4g} "
                       "against {:.4g} at random, local Q {:.4g} against {:.4g}",
                       last_order->s, last_order->ladders, last_order->mean_length, last_order->max_length,
                       last_order->rings, last_order->lambda_global, last_order->lambda_global_baseline,
                       last_order->lambda_local, last_order->lambda_local_baseline);
        }
        print_line("  {}", density_summary);
        print_line("  {}", order_event_summary);
        if (!component_summary.empty()) {
            print_line("  {}", component_summary);
        }
        if (!overlap_summary.empty()) {
            print_line("  overlap of pair distances (changed by less than {:.4g} sigma), tau_c where it reaches 1/e, "
                       "and free sticker slots P_u, from each age:{}",
                       overlap_threshold, overlap_summary);
        }
        if (!frames.stop_reason().empty()) {
            print_line("# frames read up to {}", frames.stop_reason());
        }
        if (!stress_summary.empty()) {
            print_line("{}", stress_summary);
        }
    }
    return 0;
}

}  // namespace mnemo::app

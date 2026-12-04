#include "analysis/risk/risk_rows.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <utility>

#include "analysis/risk/event_log.hpp"
#include "analysis/run_reader.hpp"
#include "graph/bead_reference.hpp"
#include "graph/frame_graph.hpp"
#include "graph/resistance.hpp"
#include "graph/shortest_path.hpp"
#include "io/frame_codec.hpp"
#include "io/record.hpp"

namespace mnemo::analysis::risk {
namespace {

// The worst relative excesses of one frame, merged over frames afterwards.
struct FrameStats {
    std::size_t tree_rows = 0;
    double tree_worst = 0.0;
    double rayleigh_worst = -1.0;
    std::size_t largest = 0;
    double path_tree_worst = 0.0;
    double path_order_worst = -1.0;
    std::size_t path_shorter = 0;
};

struct Scratch {
    std::vector<double> matrix;
    std::vector<graph::TwoChainResistance> two;
    std::vector<graph::TwoChainPath> path;
    std::vector<std::uint8_t> query;
    std::vector<std::uint8_t> chain_has_pair;
};

FrameRows rows_of_frame(const graph::StickerChains& chains, const io::GraphSnapshot& snapshot, std::uint64_t step,
                        std::uint8_t window, const EventLog& log, std::uint64_t horizon,
                        const std::vector<double>& weights, bool shortest, const linalg::SpdKernels& kernels,
                        Scratch& scratch, FrameStats& stats) {
    const graph::FrameGraph frame(chains, snapshot);
    const std::size_t nw = weights.size();
    scratch.chain_has_pair.assign(chains.chains(), 0);
    for (const graph::ChainPair& pair : frame.pairs()) {
        scratch.chain_has_pair[pair.lower] = 1;
        scratch.chain_has_pair[pair.upper] = 1;
    }
    scratch.query.assign(chains.motifs(), 0);
    for (std::uint32_t m = 0; m < chains.motifs(); ++m) {
        scratch.query[m] = static_cast<std::uint8_t>(frame.degree(m) < 2 && scratch.chain_has_pair[chains.chain[m]] != 0);
    }
    std::vector<graph::NetworkResistance> nets;
    nets.reserve(nw);
    for (const double w : weights) {
        nets.emplace_back(frame, w, scratch.query, kernels, scratch.matrix);
        stats.largest = std::max(stats.largest, nets.back().largest());
    }
    scratch.two.resize(nw);
    scratch.path.resize(nw);

    std::vector<RiskRow> rows;
    std::vector<double> rf;
    std::vector<double> r2;
    std::vector<double> d2;
    for (const graph::ChainPair& pair : frame.pairs()) {
        for (std::size_t k = 0; k < nw; ++k) {
            scratch.two[k].build(frame, pair, weights[k], kernels, scratch.matrix);
            if (shortest) {
                scratch.path[k].build(frame, pair, weights[k]);
            }
        }
        const std::span<const graph::Anchor> anchors = frame.anchors(pair);
        const bool loop = frame.has_loop(pair.lower) || frame.has_loop(pair.upper);
        const std::span<const std::uint32_t> pair_events = log.chain_pair_events(pair.lower, pair.upper);
        const std::size_t lo = log.first_after(pair_events, step);
        const std::size_t no_hit_hi = log.first_after(pair_events, step + horizon);
        for (std::uint32_t a = chains.first_motif[pair.lower]; a < chains.first_motif[pair.lower + 1]; ++a) {
            if (frame.degree(a) >= 2) {
                continue;
            }
            for (std::uint32_t b = chains.first_motif[pair.upper]; b < chains.first_motif[pair.upper + 1]; ++b) {
                if (frame.degree(b) >= 2 || frame.linked(a, b)) {
                    continue;
                }
                RiskRow row;
                row.a = a;
                row.b = b;
                row.dsum = static_cast<std::uint8_t>(frame.degree(a) + frame.degree(b));
                row.lab = static_cast<std::uint8_t>(frame.label(a) + frame.label(b));
                row.nanc = static_cast<std::uint16_t>(pair.count);
                row.loop = static_cast<std::uint8_t>(loop);
                row.lraw = static_cast<std::uint32_t>(graph::backbone_path(chains, a, b, anchors));
                const std::span<const std::uint32_t> links = log.links_of(a, b);
                const std::size_t next = log.first_after(links, step);
                std::size_t hi = no_hit_hi;
                if (next < links.size() && log.step(links[next]) <= step + horizon) {
                    const std::uint32_t event = links[next];
                    row.hit = 1;
                    row.delay = static_cast<std::uint32_t>(log.step(event) - step);
                    hi = static_cast<std::size_t>(std::lower_bound(pair_events.begin(), pair_events.end(), event) -
                                                  pair_events.begin());
                    int anchors_before = static_cast<int>(pair.count);
                    for (std::size_t t = lo; t < hi; ++t) {
                        anchors_before += log.events()[pair_events[t]].kind == stickers::ReactionKind::kLink ? 1 : -1;
                    }
                    row.nanc_pre = static_cast<std::int16_t>(anchors_before);
                }
                row.stable = static_cast<std::uint8_t>(lo == hi);
                rows.push_back(row);
                for (std::size_t k = 0; k < nw; ++k) {
                    const double r = nets[k].resistance(a, b);
                    const double r_two = scratch.two[k].resistance(a, b);
                    const double l = static_cast<double>(row.lraw) + 1.0 / weights[k];
                    rf.push_back(r);
                    r2.push_back(r_two);
                    stats.rayleigh_worst = std::max({stats.rayleigh_worst, (r - r_two) / r_two, (r_two - l) / l});
                    if (pair.count == 1 && !loop) {
                        stats.tree_worst = std::max(stats.tree_worst, std::abs(l - r_two) / r_two);
                        ++stats.tree_rows;
                    }
                    if (shortest) {
                        const double d = scratch.path[k].distance(a, b);
                        d2.push_back(d);
                        stats.path_order_worst = std::max({stats.path_order_worst, (r_two - d) / d, (d - l) / l});
                        if (pair.count == 1 && !loop) {
                            stats.path_tree_worst = std::max(stats.path_tree_worst, std::abs(l - d) / l);
                        }
                        if (k + 1 == nw && d < l * (1.0 - 1e-9)) {
                            ++stats.path_shorter;
                        }
                    }
                }
            }
        }
    }
    // Rows sorted by (a, b); resistances follow, w-major.
    std::vector<std::size_t> order(rows.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::sort(order.begin(), order.end(), [&](std::size_t x, std::size_t y) {
        return rows[x].a != rows[y].a ? rows[x].a < rows[y].a : rows[x].b < rows[y].b;
    });
    FrameRows out;
    out.step = step;
    out.window = window;
    out.rows.resize(rows.size());
    out.rf.resize(rows.size() * nw);
    out.r2.resize(rows.size() * nw);
    out.d2.resize(shortest ? rows.size() * nw : 0);
    for (std::size_t i = 0; i < order.size(); ++i) {
        out.rows[i] = rows[order[i]];
        for (std::size_t k = 0; k < nw; ++k) {
            out.rf[k * rows.size() + i] = rf[order[i] * nw + k];
            out.r2[k * rows.size() + i] = r2[order[i] * nw + k];
            if (shortest) {
                out.d2[k * rows.size() + i] = d2[order[i] * nw + k];
            }
        }
    }
    return out;
}

// R2 of the rows of the first `limit` chain pairs, frame by frame, recomputed on the unreduced bead graph.
void check_reference(const model::Topology& topology, const graph::StickerChains& chains,
                     const std::vector<io::GraphSnapshot>& snapshots, const std::vector<FrameRows>& frames,
                     const std::vector<double>& weights, std::size_t limit, RowChecks& checks) {
    std::size_t pairs_done = 0;
    for (std::size_t f = 0; f < frames.size() && pairs_done < limit; ++f) {
        const graph::FrameGraph frame(chains, snapshots[f]);
        const FrameRows& rows = frames[f];
        for (const graph::ChainPair& pair : frame.pairs()) {
            if (pairs_done >= limit) {
                break;
            }
            bool any = false;
            for (std::size_t k = 0; k < weights.size(); ++k) {
                const graph::BeadTwoChainReference reference(topology, frame, pair, weights[k]);
                std::optional<graph::BeadTwoChainPath> path;
                if (!rows.d2.empty()) {
                    path.emplace(topology, frame, pair, weights[k]);
                }
                for (std::size_t i = 0; i < rows.rows.size(); ++i) {
                    const RiskRow& row = rows.rows[i];
                    if (chains.chain[row.a] != pair.lower || chains.chain[row.b] != pair.upper) {
                        continue;
                    }
                    const double expected = reference.resistance(row.a, row.b);
                    const double got = rows.r2[k * rows.rows.size() + i];
                    checks.reference_worst = std::max(checks.reference_worst, std::abs(got - expected) / expected);
                    ++checks.reference_rows;
                    any = true;
                    if (path) {
                        const double d_bead = path->distance(row.a, row.b);
                        const double d = rows.d2[k * rows.rows.size() + i];
                        checks.path_reference_worst = std::max(checks.path_reference_worst, std::abs(d - d_bead) / d_bead);
                        ++checks.path_reference_rows;
                    }
                }
            }
            pairs_done += any ? 1U : 0U;
        }
    }
}

}  // namespace

FrameRows frame_rows(const graph::StickerChains& chains, const io::GraphSnapshot& snapshot, std::uint64_t step,
                     std::uint8_t window, const EventLog& log, std::uint64_t horizon_steps,
                     const std::vector<double>& weights, const linalg::SpdKernels& kernels) {
    Scratch scratch;
    FrameStats stats;
    return rows_of_frame(chains, snapshot, step, window, log, horizon_steps, weights, false, kernels, scratch, stats);
}

RunRows extract_risk_rows(const std::filesystem::path& run, const RowParams& params, const linalg::SpdKernels& kernels,
                          exec::Executor& executor) {
    if (params.weights.empty()) {
        throw std::invalid_argument("risk rows: no w given");
    }
    for (const double w : params.weights) {
        if (!(w > 0.0) || !std::isfinite(w)) {
            throw std::invalid_argument(std::format("risk rows: w = {} is not positive", w));
        }
    }
    RunRows out;
    out.run = run;
    out.params = params;
    const std::filesystem::path traj = run / "traj.mnm";

    // Frame steps and offsets without decoding, then the frames of the windows.
    io::RecordReader reader(traj);
    const RunInfo info = read_run_info(reader, traj, "traj");
    std::vector<std::uint64_t> steps;
    std::vector<std::uint64_t> offsets;
    while (const std::optional<io::Record> record = reader.next(true)) {
        if (record->kind == io::RecordKind::kFrame) {
            steps.push_back(record->step);
            offsets.push_back(record->offset);
        }
    }
    out.dt = info.options.integrator.dt;
    out.plan = plan_frames(steps, out.dt, params.windows);
    const graph::StickerChains chains = graph::StickerChains::of(info.topology);
    out.chains = chains.chains();
    out.motifs = chains.motifs();
    out.beads = info.topology.bead_count();
    std::vector<io::GraphSnapshot> snapshots;
    snapshots.reserve(out.plan.steps.size());
    for (const std::size_t index : out.plan.frame_index) {
        const std::optional<io::Record> record = io::read_record_at(traj, offsets[index]);
        if (!record) {
            throw io::FormatError(std::format("{}: the frame at step {} is damaged", traj.string(), steps[index]));
        }
        io::Frame frame = io::decode_frame(record->payload, info.topology);
        if (!frame.has_graph) {
            throw io::FormatError(std::format("{}: the frame at step {} has no graph", traj.string(), steps[index]));
        }
        snapshots.push_back(std::move(frame.graph));
    }

    const EventLog log(run / "events.mnm", chains);
    out.checks.events = log.link_count();
    out.checks.frames = out.plan.steps.size();
    out.checks.mismatched_frames = log.count_mismatches(out.plan.steps, snapshots);
    if (out.checks.mismatched_frames != 0) {
        throw std::runtime_error(std::format("{}: {} of {} frames differ from the graph replayed from events.mnm",
                                             run.string(), out.checks.mismatched_frames, out.checks.frames));
    }

    out.frames.resize(out.plan.steps.size());
    std::vector<FrameStats> stats(out.plan.steps.size());
    std::vector<Scratch> scratch(executor.size());
    executor.for_each_dynamic(out.plan.steps.size(), [&](std::size_t f, std::size_t worker) {
        out.frames[f] = rows_of_frame(chains, snapshots[f], out.plan.steps[f], out.plan.window[f], log,
                                      out.plan.horizon_steps, params.weights, params.shortest, kernels, scratch[worker],
                                      stats[f]);
    });
    for (std::size_t f = 0; f < stats.size(); ++f) {
        out.checks.rows += out.frames[f].rows.size();
        out.checks.tree_rows += stats[f].tree_rows;
        out.checks.tree_worst = std::max(out.checks.tree_worst, stats[f].tree_worst);
        out.checks.rayleigh_worst = std::max(out.checks.rayleigh_worst, stats[f].rayleigh_worst);
        out.checks.largest_component = std::max(out.checks.largest_component, stats[f].largest);
        out.checks.path_tree_worst = std::max(out.checks.path_tree_worst, stats[f].path_tree_worst);
        out.checks.path_order_worst = std::max(out.checks.path_order_worst, stats[f].path_order_worst);
        out.checks.path_shorter_rows += stats[f].path_shorter;
    }
    check_reference(info.topology, chains, snapshots, out.frames, params.weights, params.reference_pairs, out.checks);

    if (!(out.checks.tree_worst <= kTreeLimit)) {
        throw std::runtime_error(std::format("{}: L and R2 differ by {:.3g} on a row with one anchor and no loop",
                                             run.string(), out.checks.tree_worst));
    }
    if (!(out.checks.rayleigh_worst <= kRayleighLimit)) {
        throw std::runtime_error(
            std::format("{}: R <= R2 <= L fails by {:.3g} (relative)", run.string(), out.checks.rayleigh_worst));
    }
    if (!(out.checks.reference_worst <= kReferenceLimit)) {
        throw std::runtime_error(std::format("{}: R2 differs from the bead-level reference by {:.3g}", run.string(),
                                             out.checks.reference_worst));
    }
    if (params.shortest) {
        if (!(out.checks.path_tree_worst <= kTreeLimit)) {
            throw std::runtime_error(std::format("{}: L and D2 differ by {:.3g} on a row with one anchor and no loop",
                                                 run.string(), out.checks.path_tree_worst));
        }
        if (!(out.checks.path_order_worst <= kRayleighLimit)) {
            throw std::runtime_error(
                std::format("{}: R2 <= D2 <= L fails by {:.3g} (relative)", run.string(), out.checks.path_order_worst));
        }
        if (!(out.checks.path_reference_worst <= kReferenceLimit) || out.checks.path_reference_rows == 0) {
            throw std::runtime_error(std::format("{}: D2 differs from the bead-level path by {:.3g} on {} rows",
                                                 run.string(), out.checks.path_reference_worst,
                                                 out.checks.path_reference_rows));
        }
    }
    return out;
}

}  // namespace mnemo::analysis::risk

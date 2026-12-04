#pragma once

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <vector>

#include "analysis/risk/event_log.hpp"
#include "analysis/risk/frame_plan.hpp"
#include "exec/executor.hpp"
#include "graph/sticker_chains.hpp"
#include "io/graph_codec.hpp"
#include "linalg/spd.hpp"

namespace mnemo::analysis::risk {

// The rows of the risk set of a run (docs/analysis.md, "Second link: risk set, anchors and resistances").
struct RowParams {
    WindowSpec windows;
    std::vector<double> weights{0.75, 1.3};  // w of the sticker edges for L, R2 and R
    std::size_t reference_pairs = 40;        // chain pairs per run whose R2 is recomputed on the bead graph
    bool shortest = false;                   // also D2, the shortest path on the two-chain graph (post hoc column)
};

// One row: a frame s and a free pair of motifs a < b on two chains that share an edge.
struct RiskRow {
    std::uint32_t a = 0;
    std::uint32_t b = 0;
    std::uint32_t lraw = 0;      // shortest backbone path through one anchor, in bonds
    std::uint32_t delay = 0;     // steps from s to the first a-b link in (s, s + horizon]; 0 without one
    std::uint16_t nanc = 0;      // edges between the two chains at s
    std::int16_t nanc_pre = -1;  // edges between them just before that link; -1 without one
    std::uint8_t dsum = 0;       // degree of a plus degree of b at s
    std::uint8_t lab = 0;        // O labels among a and b at s
    std::uint8_t loop = 0;       // an edge inside the chain of a or of b at s
    std::uint8_t hit = 0;        // the a-b link
    std::uint8_t stable = 0;     // no edge between the two chains made or broken from s to the link (or s + horizon)

    [[nodiscard]] std::uint8_t stratum() const noexcept { return static_cast<std::uint8_t>(3 * dsum + lab); }
};

// The rows of one frame, sorted by (a, b), and their resistances, w-major: rf[k * rows + i] at weights[k].
struct FrameRows {
    std::uint64_t step = 0;
    std::uint8_t window = 0;
    std::vector<RiskRow> rows;
    std::vector<double> rf;
    std::vector<double> r2;
    std::vector<double> d2;  // empty unless RowParams::shortest
};

// What the extraction checked on its way (each check that fails throws, see extract_risk_rows).
struct RowChecks {
    std::size_t frames = 0;
    std::size_t mismatched_frames = 0;
    std::size_t rows = 0;
    std::size_t events = 0;
    std::size_t reference_rows = 0;  // rows of the first reference_pairs chain pairs, recomputed on the bead graph
    double reference_worst = 0.0;    // largest |R2 - R2_bead| / R2_bead
    std::size_t tree_rows = 0;       // rows with one anchor and no loop, at every w
    double tree_worst = 0.0;         // largest |L - R2| / R2 there
    double rayleigh_worst = -1.0;    // largest of (R - R2) / R2 and (R2 - L) / L over rows and w: at most 0 in exact arithmetic
    std::size_t largest_component = 0;  // reduced nodes of the largest component solved
    // With RowParams::shortest only (not written to risk_rows.mnm):
    std::size_t path_reference_rows = 0;  // rows of the first reference_pairs chain pairs, D2 on the bead graph
    double path_reference_worst = 0.0;    // largest |D2 - D2_bead| / D2_bead
    double path_tree_worst = 0.0;         // largest |L - D2| / L on rows with one anchor and no loop
    double path_order_worst = -1.0;       // largest of (R2 - D2) / D2 and (D2 - L) / L: at most 0 in exact arithmetic
    std::size_t path_shorter_rows = 0;    // rows with D2 < L (1e-9 relative) at the last w
};

struct RunRows {
    std::filesystem::path run;
    RowParams params;
    FramePlan plan;
    double dt = 0.0;
    std::size_t chains = 0;
    std::size_t motifs = 0;
    std::size_t beads = 0;
    std::vector<FrameRows> frames;
    RowChecks checks;
};

// Fatal limits of the checks: frames that differ from the replayed log, the tree identity L = R2, Rayleigh's
// R <= R2 <= L (relative excess) and the bead-level reference.
inline constexpr double kTreeLimit = 1e-9;
inline constexpr double kRayleighLimit = 1e-9;
inline constexpr double kReferenceLimit = 1e-8;

// The rows of one frame at `step` as extract_risk_rows builds them, from the frame's graph (which must be the log
// replayed through `step`, events of that step included) and the log. Each pair a < b on two chains that share an
// edge, both of degree < 2 and not linked, is a row; hit when the log links a-b at a step in (step, step +
// horizon_steps]; nanc_pre counts the edges between the two chains after every event logged before that link;
// stable when no edge between the two chains is made or broken in (step, link) or, without a hit, in (step, step
// + horizon_steps].
[[nodiscard]] FrameRows frame_rows(const graph::StickerChains& chains, const io::GraphSnapshot& snapshot,
                                   std::uint64_t step, std::uint8_t window, const EventLog& log,
                                   std::uint64_t horizon_steps, const std::vector<double>& weights,
                                   const linalg::SpdKernels& kernels);

// Reads traj.mnm and events.mnm of a run, picks the frames of the windows, checks each frame's graph against the
// replayed log, and builds the rows of every frame. Frames are spread over the executor's workers; each frame is
// computed by one worker alone, so the rows do not depend on the number of workers. Throws std::runtime_error
// when a check fails, and the reader's or plan's exceptions.
[[nodiscard]] RunRows extract_risk_rows(const std::filesystem::path& run, const RowParams& params,
                                        const linalg::SpdKernels& kernels, exec::Executor& executor);

}  // namespace mnemo::analysis::risk

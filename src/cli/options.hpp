#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

#include "forces/params.hpp"
#include "md/params.hpp"
#include "md/strain.hpp"
#include "stickers/params.hpp"

namespace mnemo::cli {

enum class Command {
    kNone,
    kInfo,
    kBenchForces,
    kRun,
    kExport,
    kAnalyze,
    kValidate,
    kOrderSurvival,
    kOrderThresholds,
    kOrderEndpoints,
    kStrainResponse,
    kRiskRows,
    kRiskFit,
    kRiskScore
};

// What an order event follows: aligned clusters of O motifs, or O-O components (docs/analysis.md).
enum class OrderObject { kAligned, kComponent };

// Where a new run puts its beads: on a simple cubic lattice (n^3 beads, any density up to a melt), as
// random self-avoiding chains (any bead count, dilute systems), or as a dense block across the box with
// empty space above and below it (a slab, for direct coexistence).
enum class Start { kLattice, kGas, kSlab, kDrop };

struct SystemOptions {
    std::size_t chains = 128;
    std::size_t beads_per_chain = 32;
    std::size_t motifs_per_chain = 4;
    std::size_t motif_length = 4;
    double density = 0.85;       // of the whole box
    double box_ratio = 1.0;      // Lz / Lx, with Lx = Ly
    double slab_density = 0.85;  // of the block of the slab start
    double jitter = 0.05;
    Start start = Start::kLattice;
    std::uint8_t start_motif_state = 0;  // of every motif in a new run, as StickerState::z: 0 = D, 1 = O
};

// The commands of the second-link risk set: -risk-rows, -risk-fit, -risk-score (docs/analysis.md, "Second link").
struct RiskOptions {
    // runs (-risk-rows) or rows files (-risk-fit): a directory or a list file; -risk-score: a directory with one
    // subdirectory of replicas per system
    std::string input;
    std::vector<double> ages{1000.0, 10000.0, 19000.0};  // tau0 from each run's first frame
    double half = 500.0;                                 // tau0: half width of each window
    double horizon = 2.0;                                // tau0: an event counts in (s, s + horizon]
    std::vector<double> weights{0.75, 1.3};              // w of the sticker edges for L, R2 and R
    bool npy = false;                                    // also write the rows as .npy columns
    bool shortest = false;                               // also D2 (two-chain shortest path) in the .npy columns
    std::size_t reference_pairs = 40;                    // chain pairs per run checked on the bead graph
    double rmin = 10.0;                                  // -risk-fit, -risk-score: rows with R >= rmin
    std::string models = "M0,ML,MR2,ML+R2,MR";           // -risk-fit: the models
    std::string coef;                                    // -risk-score: the coefficient file of -risk-fit
    std::size_t boot = 2000;                             // -risk-score: bootstrap resamples over replicas
    std::string boot_indices;                            // -risk-score: a .npy matrix of replica indices instead
    std::string bands = "0.8:1.25,0.8:1.2";              // -risk-score: decision bands of O/E and of the slope b
    std::size_t min_events = 300;                        // -risk-score: T2 groups with fewer events stay undecided
    std::string claim;                                   // -risk-score: "W:REPLICATE", the transfer claim at w W
};

// Everything a run reads from arg.in or the command line.
struct Options {
    Command command = Command::kNone;
    bool help = false;
    std::string simd = "auto";
    std::size_t threads = 1;
    std::uint64_t seed = 1;
    std::size_t evaluations = 1000;
    std::size_t steps = 1000;
    std::size_t thermo_every = 100;
    std::size_t traj_every = 1000;  // 0: no trajectory
    double traj_quantum = 1e-3;
    bool traj_velocities = false;
    double velocity_quantum = 1e-3;
    std::size_t checkpoint_every = 100000;  // 0: a checkpoint at the end only
    std::size_t stress_every = 0;           // steps between stress.mnm rows; 0: no stress output
    bool continue_run = false;              // -continue
    double max_hours = 0.0;                 // -max-hours: wall time after which -run stops at a checkpoint; 0: none
    std::string from;                       // -from: the checkpoint a new run starts from
    std::string forbid_links;               // -forbid-links: the pairs linked in this checkpoint may not link
    std::string only_links;                 // -only-links: motifs linked in this checkpoint link only as they are there
    md::StepStrain strain{};                // -strain-axis, -strain-hencky: applied once when a -from run starts
    std::string export_path;                // -export
    std::string frames;                     // -frames first:last:stride, for -export and the profile of -analyze
    std::string analyze_dir;                // -analyze: the run directory
    std::string ages;                       // -ages first:last:stride (frame indices); empty: 0, 1, 2, 4, ...
    std::size_t msd_origins = 100;          // evenly spaced origins of the stationary MSD
    double order_radius = 2.0;              // sigma: the neighbourhood of local Q
    double profile_bin = 0.5;               // sigma: bin width of the density profile along z
    double dense_window = 0.0;              // sigma: window of the dense density; 0: lz / 6
    double dilute_window = 0.0;             // sigma: window of the dilute density; 0: lz / 6
    double stress_skip = 0.0;               // tau0 of stress rows left out before the stretch of G(t)
    double stress_lag = 0.0;                // tau0: the longest lag of G(t); 0: a quarter of the stretch
    double order_contact = 0.0;             // sigma: sticker separation of an aligned contact; 0: the run's R_link
    double order_angle = 30.0;              // degrees: largest angle between the directions of motifs in contact
    std::size_t order_size = 0;             // n_c of an order event; 0: no events
    double order_q = 0.0;                   // Q_c of an order event
    double order_persist = 0.0;             // tau0: Delta t_persist of an order event
    std::size_t order_shuffles = 20;        // shuffles of the O directions per frame, for the nulls
    double order_quench = std::numeric_limits<double>::quiet_NaN();  // tau0, T_order's origin; NaN: the run's start
    double order_horizon = 0.0;             // tau0: T_obs of -order-survival; 0: the shortest follow-up of the runs
    std::string order_runs;                 // -order-survival, -order-thresholds, -order-endpoints: a directory of
                                            // runs or a list of them
    OrderObject order_object = OrderObject::kAligned;  // the objects of order events
    std::string order_negatives;            // -order-endpoints: the matched-control runs (Neg1)
    std::string order_operating;            // -order-endpoints: the runs of rule v3's criterion 4; empty: rule v2
    double order_bend_cost = std::numeric_limits<double>::quiet_NaN();  // kT: s_iso = 1 / (1 + e^(dg0 + cost))
    std::string strain_pairs;               // -strain-response: the file that lists the pairs of branches
    RiskOptions risk{};                     // -risk-rows, -risk-fit, -risk-score
    std::string validate_tests;             // -validate: t4, t5, t6, dt or all, comma-separated
    double validate_scale = 1.0;            // run lengths of -validate; 0: the references alone
    std::uint64_t validate_seed = 0;        // K: every seed of -validate moves by 1000000 K
    std::string validate_confirm;           // a finished validation with another K, to confirm FAILs against
    std::string out_dir = ".";
    bool quiet = false;  // no progress lines on stdout (tests); not an option
    SystemOptions system{};
    forces::ForceFieldParams force_field{};
    md::IntegratorParams integrator{};
    stickers::StickerParams stickers{};
};

}  // namespace mnemo::cli

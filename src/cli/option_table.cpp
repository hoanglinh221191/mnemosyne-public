#include "cli/option_table.hpp"

#include <charconv>
#include <cmath>
#include <cstdint>
#include <format>
#include <optional>
#include <stdexcept>
#include <system_error>

namespace mnemo::cli {
namespace {

std::string lower_case(std::string_view text) {
    std::string out(text);
    for (char& c : out) {
        if (c >= 'A' && c <= 'Z') {
            c = static_cast<char>(c - 'A' + 'a');
        }
    }
    return out;
}

template <class Integer>
Integer parse_integer(std::string_view text, std::string_view what) {
    Integer value{};
    const char* first = text.data();
    const char* last = first + text.size();
    const std::from_chars_result result = std::from_chars(first, last, value);
    if (text.empty() || result.ec != std::errc{} || result.ptr != last) {
        throw std::invalid_argument(std::format("'{}' is not {}", text, what));
    }
    return value;
}

std::size_t parse_count(std::string_view text) {
    return parse_integer<std::size_t>(text, "a non-negative integer");
}

std::uint64_t parse_seed(std::string_view text) {
    return parse_integer<std::uint64_t>(text, "a non-negative 64-bit integer");
}

double parse_real(std::string_view text) {
    double value = 0.0;
    const char* first = text.data();
    const char* last = first + text.size();
    const std::from_chars_result result = std::from_chars(first, last, value);
    if (text.empty() || result.ec != std::errc{} || result.ptr != last || !std::isfinite(value)) {
        throw std::invalid_argument(std::format("'{}' is not a finite number", text));
    }
    return value;
}

template <class Value>
std::string text_of(const Value& value) {
    return std::format("{}", value);
}

md::Thermostat parse_thermostat_option(std::string_view text) {
    const std::optional<md::Thermostat> thermostat = md::parse_thermostat(lower_case(text));
    if (!thermostat) {
        throw std::invalid_argument(std::format("'{}' is not dpd, langevin or none", text));
    }
    return *thermostat;
}

bool parse_switch(std::string_view text) {
    const std::string value = lower_case(text);
    if (value == "on") {
        return true;
    }
    if (value == "off") {
        return false;
    }
    throw std::invalid_argument(std::format("'{}' is not on or off", text));
}

md::DpdWeight parse_dpd_weight_option(std::string_view text) {
    const std::optional<md::DpdWeight> weight = md::parse_dpd_weight(lower_case(text));
    if (!weight) {
        throw std::invalid_argument(std::format("'{}' is not step or linear", text));
    }
    return *weight;
}

Start parse_start_option(std::string_view text) {
    const std::string value = lower_case(text);
    if (value == "lattice") {
        return Start::kLattice;
    }
    if (value == "gas") {
        return Start::kGas;
    }
    if (value == "slab") {
        return Start::kSlab;
    }
    if (value == "drop") {
        return Start::kDrop;
    }
    throw std::invalid_argument(std::format("'{}' is not lattice, gas, slab or drop", text));
}

// Comma-separated finite numbers, at least one.
std::vector<double> parse_real_list(std::string_view text) {
    std::vector<double> values;
    std::size_t start = 0;
    while (true) {
        const std::size_t comma = text.find(',', start);
        values.push_back(parse_real(text.substr(start, comma == std::string_view::npos ? text.npos : comma - start)));
        if (comma == std::string_view::npos) {
            return values;
        }
        start = comma + 1;
    }
}

OrderObject parse_order_object(std::string_view text) {
    const std::string value = lower_case(text);
    if (value == "aligned") {
        return OrderObject::kAligned;
    }
    if (value == "component") {
        return OrderObject::kComponent;
    }
    throw std::invalid_argument(std::format("'{}' is not aligned or component", text));
}

std::string start_name(Start start) {
    switch (start) {
    case Start::kGas:
        return "gas";
    case Start::kSlab:
        return "slab";
    case Start::kDrop:
        return "drop";
    case Start::kLattice:
        break;
    }
    return "lattice";
}

int parse_axis(std::string_view text) {
    const std::string value = lower_case(text);
    if (value == "x") {
        return 0;
    }
    if (value == "y") {
        return 1;
    }
    if (value == "z") {
        return 2;
    }
    throw std::invalid_argument(std::format("'{}' is not x, y or z", text));
}

std::uint8_t parse_motif_state_option(std::string_view text) {
    const std::string value = lower_case(text);
    if (value == "d") {
        return 0;
    }
    if (value == "o") {
        return 1;
    }
    throw std::invalid_argument(std::format("'{}' is not d or o", text));
}

// Table rows. MEMBER is a member path inside Options, such as system.chains.
#define MNEMO_COMMAND(NAME, HELP, COMMAND) \
    OptionSpec { NAME, "", HELP, [](Options& o, std::string_view) { o.command = COMMAND; }, nullptr }
#define MNEMO_COUNT(NAME, HELP, MEMBER)                                                        \
    OptionSpec {                                                                               \
        NAME, "N", HELP, [](Options& o, std::string_view v) { o.MEMBER = parse_count(v); },   \
            [](const Options& o) { return text_of(o.MEMBER); }                                 \
    }
#define MNEMO_REAL(NAME, HELP, MEMBER)                                                         \
    OptionSpec {                                                                               \
        NAME, "X", HELP, [](Options& o, std::string_view v) { o.MEMBER = parse_real(v); },    \
            [](const Options& o) { return text_of(o.MEMBER); }                                 \
    }

constexpr OptionSpec kOptions[] = {
    MNEMO_COMMAND("-info", "print the CPU's SIMD support and the kernels this binary can use", Command::kInfo),
    MNEMO_COMMAND("-bench-forces", "time force evaluations on a lattice start", Command::kBenchForces),
    MNEMO_COMMAND("-run", "molecular dynamics; writes frames, reactions, energies and checkpoints to -out",
                  Command::kRun),
    OptionSpec{"-export", "FILE", "write a .mnm file as CSV (energy, stress, events) or NPY (frames) into -out",
               [](Options& o, std::string_view v) {
                   o.command = Command::kExport;
                   o.export_path = std::string(v);
               },
               nullptr},
    OptionSpec{"-help", "", "print this help", [](Options& o, std::string_view) { o.help = true; }, nullptr},

    OptionSpec{"-simd", "auto|scalar|avx|avx2|avx512|all",
               "SIMD kernels; all = every path this CPU supports (-bench-forces only)",
               [](Options& o, std::string_view v) { o.simd = lower_case(v); },
               [](const Options& o) { return o.simd; }},
    MNEMO_COUNT("-threads", "worker threads", threads),
    OptionSpec{"-seed", "N", "random seed", [](Options& o, std::string_view v) { o.seed = parse_seed(v); },
               [](const Options& o) { return text_of(o.seed); }},
    MNEMO_COUNT("-evals", "force evaluations to time (-bench-forces)", evaluations),

    MNEMO_COUNT("-chains", "number of chains", system.chains),
    MNEMO_COUNT("-beads-per-chain", "beads per chain", system.beads_per_chain),
    MNEMO_COUNT("-motifs-per-chain", "motifs per chain, evenly spaced", system.motifs_per_chain),
    MNEMO_COUNT("-motif-length", "beads per motif", system.motif_length),
    MNEMO_REAL("-density", "bead number density of the whole box (sigma^-3)", system.density),
    // Written only when it is not 1, so that the arg.in of a cubic run, which -continue compares, reads as
    // it did before the option existed.
    OptionSpec{"-box-ratio", "X", "Lz / Lx of the box, with Lx = Ly and the volume N / -density",
               [](Options& o, std::string_view v) { o.system.box_ratio = parse_real(v); },
               [](const Options& o) {
                   return o.system.box_ratio == 1.0 ? std::string() : text_of(o.system.box_ratio);
               }},
    OptionSpec{"-start", "lattice|gas|slab|drop",
               "beads of a new run: on a simple cubic lattice (n^3 beads), as random chains (dilute), as a "
               "block across the box at -slab-density, centred in z, or as a ball at -slab-density in the middle "
               "of a cubic box (drop) (-run)",
               [](Options& o, std::string_view v) { o.system.start = parse_start_option(v); },
               [](const Options& o) { return start_name(o.system.start); }},
    MNEMO_REAL("-jitter", "random offset of the lattice and slab starts, per axis (sigma)", system.jitter),
    MNEMO_REAL("-slab-density", "bead number density of the block of the slab start (sigma^-3)",
               system.slab_density),
    OptionSpec{"-start-motifs", "d|o", "state of every motif in a new run (-run)",
               [](Options& o, std::string_view v) { o.system.start_motif_state = parse_motif_state_option(v); },
               [](const Options& o) { return std::string(o.system.start_motif_state == 1 ? "o" : "d"); }},

    MNEMO_REAL("-wca-epsilon", "WCA energy scale (epsilon)", force_field.wca.epsilon),
    MNEMO_REAL("-wca-sigma", "WCA bead diameter (sigma)", force_field.wca.sigma),
    MNEMO_REAL("-fene-k", "FENE spring constant (epsilon / sigma^2)", force_field.fene.k),
    MNEMO_REAL("-fene-r0", "FENE maximum bond length (sigma)", force_field.fene.r0),
    MNEMO_REAL("-kappa-spacer", "bending constant at spacer beads (epsilon)", force_field.bend.kappa_spacer),
    MNEMO_REAL("-kappa-d", "bending constant at beads of D motifs (epsilon)", force_field.bend.kappa_d),
    MNEMO_REAL("-kappa-o", "bending constant at beads of O motifs (epsilon)", force_field.bend.kappa_o),
    MNEMO_REAL("-bend-delta", "tangent regularisation delta (sigma)", force_field.bend.delta),
    // The attraction is left out of arg.in while it is off, so that runs made before it existed still continue.
    OptionSpec{"-attraction", "X",
               "lambda: non-specific attraction between beads, the LJ well scaled by lambda on top of WCA (0: none)",
               [](Options& o, std::string_view v) { o.force_field.attraction.lambda = parse_real(v); },
               [](const Options& o) {
                   return o.force_field.attraction.lambda == 0.0 ? std::string() : text_of(o.force_field.attraction.lambda);
               }},
    OptionSpec{"-attraction-cutoff", "X", "r_c of the attraction, where it is shifted to zero (sigma)",
               [](Options& o, std::string_view v) { o.force_field.attraction.cutoff = parse_real(v); },
               [](const Options& o) {
                   return o.force_field.attraction.lambda == 0.0 ? std::string() : text_of(o.force_field.attraction.cutoff);
               }},
    MNEMO_REAL("-skin", "neighbour-list skin (sigma)", force_field.neighbor_skin),

    MNEMO_COUNT("-steps", "MD steps (-run)", steps),
    MNEMO_REAL("-dt", "time step (tau0)", integrator.dt),
    MNEMO_REAL("-kt", "temperature k_B T (epsilon)", integrator.kt),
    OptionSpec{"-thermostat", "dpd|langevin|none",
               "dpd: momentum-conserving pair thermostat; langevin: per-bead control; none: velocity Verlet",
               [](Options& o, std::string_view v) { o.integrator.thermostat = parse_thermostat_option(v); },
               [](const Options& o) { return std::string(md::thermostat_name(o.integrator.thermostat)); }},
    MNEMO_REAL("-gamma", "friction: DPD pair friction (m/tau0) or Langevin rate (1/tau0)", integrator.gamma),
    MNEMO_REAL("-dpd-cutoff", "range of the DPD pair thermostat (sigma)", integrator.dpd_cutoff),
    OptionSpec{"-dpd-weight", "step|linear", "DPD weight w_R(r): 1 or 1 - r/rc inside the cutoff; w_D = w_R^2",
               [](Options& o, std::string_view v) { o.integrator.dpd_weight = parse_dpd_weight_option(v); },
               [](const Options& o) { return std::string(md::dpd_weight_name(o.integrator.dpd_weight)); }},
    // Zone friction. All four stay out of arg.in while -zone-gamma is 0, so runs of earlier versions still continue.
    OptionSpec{"-zone-gamma", "X",
               "zone friction: one more Langevin O step of rate X (1/tau0) on the beads of the -zone-side zone of a "
               "slab normal to z, after the thermostat's; the equilibrium state is unchanged; 0: none (-run)",
               [](Options& o, std::string_view v) { o.integrator.zone_gamma = parse_real(v); },
               [](const Options& o) {
                   return o.integrator.zone_gamma == 0.0 ? std::string() : text_of(o.integrator.zone_gamma);
               }},
    OptionSpec{"-zone-side", "core|surface",
               "the zone of -zone-gamma: beads deeper than -zone-depth below the slab's surface (core) or the rest "
               "(surface), the surface lying -zone-half from the slab's centre plane (-run)",
               [](Options& o, std::string_view v) {
                   if (v == "core") {
                       o.integrator.zone_surface = false;
                   } else if (v == "surface") {
                       o.integrator.zone_surface = true;
                   } else {
                       throw std::invalid_argument("must be core or surface");
                   }
               },
               [](const Options& o) {
                   return o.integrator.zone_gamma == 0.0 ? std::string()
                                                         : std::string(o.integrator.zone_surface ? "surface" : "core");
               }},
    OptionSpec{"-zone-depth", "D", "depth below the slab's surface where the two zones of -zone-gamma meet (sigma)",
               [](Options& o, std::string_view v) { o.integrator.zone_depth = parse_real(v); },
               [](const Options& o) {
                   return o.integrator.zone_gamma == 0.0 ? std::string() : text_of(o.integrator.zone_depth);
               }},
    OptionSpec{"-zone-half", "H",
               "half-thickness of the slab for -zone-gamma: its surface lies H from the centre plane (sigma)",
               [](Options& o, std::string_view v) { o.integrator.zone_half = parse_real(v); },
               [](const Options& o) {
                   return o.integrator.zone_gamma == 0.0 ? std::string() : text_of(o.integrator.zone_half);
               }},
    // Stays out of arg.in unless the zone is a sphere, so slab runs keep their arg.in.
    OptionSpec{"-zone-shape", "slab|sphere",
               "the body of -zone-gamma: a slab normal to z, or a droplet (sphere), whose core zone is the beads "
               "closer than -zone-half minus -zone-depth to its centre of mass, -zone-half being its radius (-run)",
               [](Options& o, std::string_view v) {
                   if (v == "slab") {
                       o.integrator.zone_sphere = false;
                   } else if (v == "sphere") {
                       o.integrator.zone_sphere = true;
                   } else {
                       throw std::invalid_argument("must be slab or sphere");
                   }
               },
               [](const Options& o) {
                   return o.integrator.zone_gamma != 0.0 && o.integrator.zone_sphere ? std::string("sphere")
                                                                                     : std::string();
               }},
    MNEMO_COUNT("-thermo-every", "steps between energy rows (-run)", thermo_every),
    MNEMO_COUNT("-traj-every", "steps between frames; 0 writes no trajectory (-run)", traj_every),
    MNEMO_REAL("-traj-quantum", "grid spacing of frame positions (sigma)", traj_quantum),
    OptionSpec{"-traj-velocities", "on|off", "store velocities in frames too (-run)",
               [](Options& o, std::string_view v) { o.traj_velocities = parse_switch(v); },
               [](const Options& o) { return std::string(o.traj_velocities ? "on" : "off"); }},
    MNEMO_REAL("-velocity-quantum", "grid spacing of frame velocities (sigma / tau0)", velocity_quantum),
    MNEMO_COUNT("-checkpoint-every", "steps between checkpoints; 0 writes one at the end only (-run)",
                checkpoint_every),
    // Left out of arg.in when 0, so that runs from before stress output still continue.
    OptionSpec{"-stress-every", "N", "steps between pressure-tensor rows in stress.mnm; 0 writes none (-run)",
               [](Options& o, std::string_view v) { o.stress_every = parse_count(v); },
               [](const Options& o) { return o.stress_every == 0 ? std::string() : text_of(o.stress_every); }},
    OptionSpec{"-continue", "", "go on with the run in -out from its newest checkpoint up to -steps (-run)",
               [](Options& o, std::string_view) { o.continue_run = true; }, nullptr},
    OptionSpec{"-max-hours", "X", "stop at a checkpoint once X hours of wall time have passed, with exit code 3, so "
               "that -continue goes on from there; 0: no limit (-run)",
               [](Options& o, std::string_view v) { o.max_hours = parse_real(v); }, nullptr},
    OptionSpec{"-from", "FILE", "start a new run in -out from this checkpoint, -steps steps long (-run)",
               [](Options& o, std::string_view v) { o.from = std::string(v); },
               [](const Options& o) { return o.from; }},
    // Both left out of arg.in without a strain, so that every other run reads as it did before they existed.
    OptionSpec{"-strain-axis", "x|y|z", "axis of the step strain of -strain-hencky (-run)",
               [](Options& o, std::string_view v) { o.strain.axis = parse_axis(v); },
               [](const Options& o) {
                   return o.strain.active() ? std::string(1, "xyz"[o.strain.axis]) : std::string();
               }},
    OptionSpec{"-strain-hencky", "X",
               "E: a step strain when a -from run starts, the volume-preserving extension F = diag(e^E, e^(-E/2), "
               "e^(-E/2)) along -strain-axis of the box and positions, with the velocities times F^-T; 0: none (-run)",
               [](Options& o, std::string_view v) { o.strain.hencky = parse_real(v); },
               [](const Options& o) { return o.strain.active() ? text_of(o.strain.hencky) : std::string(); }},
    OptionSpec{"-frames", "FIRST:LAST:STRIDE",
               "frame indices to export (-export) or to average the density profile over (-analyze), LAST included",
               [](Options& o, std::string_view v) { o.frames = std::string(v); }, nullptr},
    OptionSpec{"-analyze", "DIR",
               "MSD, bond survival and memory, O ladders, Q, aligned clusters and the order event, density profile, "
               "overlap and G(t) of the run in DIR, as CSV in -out",
               [](Options& o, std::string_view v) {
                   o.command = Command::kAnalyze;
                   o.analyze_dir = std::string(v);
               },
               nullptr},
    OptionSpec{"-ages", "FIRST:LAST:STRIDE", "frames whose time is an age t_w; default 0, 1, 2, 4, ... (-analyze)",
               [](Options& o, std::string_view v) { o.ages = std::string(v); }, nullptr},
    OptionSpec{"-msd-origins", "N", "evenly spaced origins of the stationary MSD (-analyze)",
               [](Options& o, std::string_view v) { o.msd_origins = parse_count(v); }, nullptr},
    OptionSpec{"-order-radius", "X", "neighbourhood of local Q, sticker to sticker (sigma) (-analyze)",
               [](Options& o, std::string_view v) { o.order_radius = parse_real(v); }, nullptr},
    OptionSpec{"-profile-bin", "X", "bin width of the density profile along z (sigma) (-analyze)",
               [](Options& o, std::string_view v) { o.profile_bin = parse_real(v); }, nullptr},
    OptionSpec{"-dense-window", "X", "width of the window of the dense density, centred on the slab (sigma); "
               "0: lz / 6 (-analyze)",
               [](Options& o, std::string_view v) { o.dense_window = parse_real(v); }, nullptr},
    OptionSpec{"-dilute-window", "X", "width of the window of the dilute density, farthest from the slab "
               "(sigma); 0: lz / 6 (-analyze)",
               [](Options& o, std::string_view v) { o.dilute_window = parse_real(v); }, nullptr},
    OptionSpec{"-stress-skip", "X", "tau0 of stress rows left out before the stationary stretch of G(t) (-analyze)",
               [](Options& o, std::string_view v) { o.stress_skip = parse_real(v); }, nullptr},
    OptionSpec{"-stress-lag", "X", "longest lag of G(t) (tau0); 0: a quarter of the stretch (-analyze)",
               [](Options& o, std::string_view v) { o.stress_lag = parse_real(v); }, nullptr},
    OptionSpec{"-order-contact", "X", "aligned clusters: largest sticker separation of a contact (sigma); 0: the "
               "run's -link-r0 (-analyze, -order-survival)",
               [](Options& o, std::string_view v) { o.order_contact = parse_real(v); }, nullptr},
    OptionSpec{"-order-angle", "X", "aligned clusters: largest angle between the directions of motifs in contact "
               "(degrees)",
               [](Options& o, std::string_view v) { o.order_angle = parse_real(v); }, nullptr},
    OptionSpec{"-order-size", "N", "n_c: an order event needs an aligned cluster of at least N O motifs; 0: no events",
               [](Options& o, std::string_view v) { o.order_size = parse_count(v); }, nullptr},
    OptionSpec{"-order-q", "X", "Q_c: the least lambda_max of Q of that cluster",
               [](Options& o, std::string_view v) { o.order_q = parse_real(v); }, nullptr},
    OptionSpec{"-order-persist", "X", "Delta t_persist: how long such a cluster must last, keeping half of its members "
               "from frame to frame (tau0)",
               [](Options& o, std::string_view v) { o.order_persist = parse_real(v); }, nullptr},
    OptionSpec{"-order-shuffles", "N", "shuffles of the O directions per frame, for the null of the aligned "
               "clusters (0: none, -analyze) and of the Pbar2 of O-O components",
               [](Options& o, std::string_view v) { o.order_shuffles = parse_count(v); }, nullptr},
    OptionSpec{"-order-object", "aligned|component",
               "what order events follow: aligned clusters, or O-O components of at least -order-size motifs whose "
               "Pbar2 lies above the null (-analyze, -order-survival)",
               [](Options& o, std::string_view v) { o.order_object = parse_order_object(v); }, nullptr},
    OptionSpec{"-order-quench", "X", "time of the quench, where T_order starts (tau0); default: the start of the run",
               [](Options& o, std::string_view v) { o.order_quench = parse_real(v); }, nullptr},
    OptionSpec{"-order-survival", "DIR|FILE",
               "order events of replicas, the runs in DIR or listed in FILE, and the Kaplan-Meier survival of "
               "T_order, as CSV in -out",
               [](Options& o, std::string_view v) {
                   o.command = Command::kOrderSurvival;
                   o.order_runs = std::string(v);
               },
               nullptr},
    OptionSpec{"-order-thresholds", "DIR|FILE",
               "n_c, Q_c and Delta t_persist from the runs of a control, in DIR or listed in FILE, by the rule of "
               "docs/analysis.md, with the control's false-alarm rate; thresholds.in in -out",
               [](Options& o, std::string_view v) {
                   o.command = Command::kOrderThresholds;
                   o.order_runs = std::string(v);
               },
               nullptr},
    OptionSpec{"-order-horizon", "X", "T_obs of P(T_order <= T_obs) and the restricted mean (tau0); 0: the shortest "
               "follow-up of the runs (-order-survival, -order-thresholds)",
               [](Options& o, std::string_view v) { o.order_horizon = parse_real(v); }, nullptr},
    OptionSpec{"-order-endpoints", "DIR|FILE",
               "the endpoint family E(L, Dt) on O-O components over model runs, in DIR or listed in FILE, and "
               "-order-negatives: the four criteria and the endpoint they choose, as CSV in -out",
               [](Options& o, std::string_view v) {
                   o.command = Command::kOrderEndpoints;
                   o.order_runs = std::string(v);
               },
               nullptr},
    OptionSpec{"-order-negatives", "DIR|FILE", "the matched-control runs (Neg1) of -order-endpoints",
               [](Options& o, std::string_view v) { o.order_negatives = std::string(v); }, nullptr},
    OptionSpec{"-order-operating", "DIR|FILE",
               "rule v3 of -order-endpoints: model runs on which criterion 4 is judged at each of their dg0 (the "
               "operating dg0 and d*); they count for criteria 1-3 too. Without it, rule v2",
               [](Options& o, std::string_view v) { o.order_operating = std::string(v); }, nullptr},
    OptionSpec{"-order-bend-cost", "X",
               "the bending free energy an isolated motif pays to be O (kT): s_iso = 1 / (1 + e^(dg0 + X)) "
               "(-order-endpoints)",
               [](Options& o, std::string_view v) { o.order_bend_cost = parse_real(v); }, nullptr},
    OptionSpec{"-strain-response", "FILE",
               "step-strain response G(t_w + t, t_w) of the pairs of branches FILE lists, one per line as 'plus minus "
               "zero label group' (zero: the run without strain, or -), with bootstrap intervals over the labels, the "
               "even part, the kinetic temperatures and the order checks, as CSV in -out",
               [](Options& o, std::string_view v) {
                   o.command = Command::kStrainResponse;
                   o.strain_pairs = std::string(v);
               },
               nullptr},
    OptionSpec{"-risk-rows", "DIR|FILE",
               "the risk set of the second link (docs/analysis.md, \"Second link\") of the runs in DIR or listed in "
               "FILE: rows of free motif pairs on chains that share an edge, with anchors, L, R2, R and the event; "
               "risk_rows.mnm per run under -out",
               [](Options& o, std::string_view v) {
                   o.command = Command::kRiskRows;
                   o.risk.input = std::string(v);
               },
               nullptr},
    OptionSpec{"-risk-ages", "X,Y,...", "ages of the risk windows from each run's first frame (tau0) (-risk-rows)",
               [](Options& o, std::string_view v) { o.risk.ages = parse_real_list(v); }, nullptr},
    OptionSpec{"-risk-half", "X", "half width of each risk window (tau0) (-risk-rows)",
               [](Options& o, std::string_view v) { o.risk.half = parse_real(v); }, nullptr},
    OptionSpec{"-risk-horizon", "X", "an event is a link made within this time after the frame (tau0) (-risk-rows)",
               [](Options& o, std::string_view v) { o.risk.horizon = parse_real(v); }, nullptr},
    OptionSpec{"-risk-w", "X,Y,...", "conductances w of the sticker edges for L, R2 and R (-risk-rows)",
               [](Options& o, std::string_view v) { o.risk.weights = parse_real_list(v); }, nullptr},
    OptionSpec{"-risk-npy", "on|off", "also write each run's rows as .npy columns in npy/ (-risk-rows)",
               [](Options& o, std::string_view v) { o.risk.npy = parse_switch(v); }, nullptr},
    OptionSpec{"-risk-d2", "on|off", "also D2, the shortest path on the two-chain graph, as .npy columns D2_<w>; "
               "needs -risk-npy on (-risk-rows)",
               [](Options& o, std::string_view v) { o.risk.shortest = parse_switch(v); }, nullptr},
    OptionSpec{"-risk-reference", "N", "chain pairs per run whose R2 is recomputed on the unreduced bead graph "
               "(-risk-rows)",
               [](Options& o, std::string_view v) { o.risk.reference_pairs = parse_count(v); }, nullptr},
    OptionSpec{"-risk-fit", "DIR|FILE",
               "stratified Poisson models of the second link (docs/analysis.md, \"-risk-fit\") on the rows files of "
               "-risk-rows in DIR or listed in FILE; coef.json and its .sha256 in -out",
               [](Options& o, std::string_view v) {
                   o.command = Command::kRiskFit;
                   o.risk.input = std::string(v);
               },
               nullptr},
    OptionSpec{"-risk-rmin", "X", "the fit and score domain: rows with R(w) >= X (-risk-fit, -risk-score)",
               [](Options& o, std::string_view v) { o.risk.rmin = parse_real(v); }, nullptr},
    OptionSpec{"-risk-models", "LIST",
               "models to fit, comma-separated: M0 (strata alone) or M with terms L, R2, R joined by +, as in "
               "ML+R2 (-risk-fit)",
               [](Options& o, std::string_view v) { o.risk.models = std::string(v); }, nullptr},
    OptionSpec{"-risk-score", "DIR",
               "scores locked models (-risk-coef) on the rows files of each system, one subdirectory of DIR per "
               "system, with a bootstrap over its replicas (docs/analysis.md, \"-risk-score\"); score.json and its "
               ".sha256 in -out",
               [](Options& o, std::string_view v) {
                   o.command = Command::kRiskScore;
                   o.risk.input = std::string(v);
               },
               nullptr},
    OptionSpec{"-risk-coef", "FILE",
               "the locked coefficients of -risk-score: coef.json of -risk-fit or a file of its layout, with its "
               "SHA-256 in FILE.sha256 or in FILE with the extension replaced by .sha256",
               [](Options& o, std::string_view v) { o.risk.coef = std::string(v); }, nullptr},
    OptionSpec{"-boot", "N", "bootstrap resamples over the replicas, drawn with Philox4x32-10 from -seed (-risk-score)",
               [](Options& o, std::string_view v) { o.risk.boot = parse_count(v); }, nullptr},
    OptionSpec{"-boot-indices", "FILE",
               "the resamples as a .npy matrix of replica indices, one row per resample, instead of -boot and -seed "
               "(-risk-score)",
               [](Options& o, std::string_view v) { o.risk.boot_indices = std::string(v); }, nullptr},
    OptionSpec{"-risk-bands", "A:B,C:D", "decision bands of O/E (A to B) and of the calibration slope b (C to D) "
               "(-risk-score)",
               [](Options& o, std::string_view v) { o.risk.bands = std::string(v); }, nullptr},
    OptionSpec{"-risk-min-events", "N", "T2 groups with fewer events stay undecided (-risk-score)",
               [](Options& o, std::string_view v) { o.risk.min_events = parse_count(v); }, nullptr},
    OptionSpec{"-risk-claim", "W:SYSTEM",
               "the transfer claim at w W: supported when every system passes T1; SYSTEM is the replicate whose "
               "failure leaves the others as description only (-risk-score)",
               [](Options& o, std::string_view v) { o.risk.claim = std::string(v); }, nullptr},
    OptionSpec{"-validate", "t4,t5,t6,dt|all",
               "P0 tests T4-T6 and the time step: references, replicas (-threads at a time), report.md in -out",
               [](Options& o, std::string_view v) {
                   o.command = Command::kValidate;
                   o.validate_tests = lower_case(v);
               },
               nullptr},
    OptionSpec{"-validate-scale", "X", "run lengths of -validate, 1 for the full tests; 0: the references alone",
               [](Options& o, std::string_view v) { o.validate_scale = parse_real(v); }, nullptr},
    OptionSpec{"-validate-seed", "K",
               "every seed of -validate (runs, reference pools and batches) moves by 1000000 K, for an independent "
               "repeat; 0: the seeds of earlier versions",
               [](Options& o, std::string_view v) { o.validate_seed = parse_seed(v); }, nullptr},
    OptionSpec{"-validate-confirm", "DIR",
               "a finished validation with another -validate-seed: a FAIL counts when the same criterion fails there "
               "too",
               [](Options& o, std::string_view v) { o.validate_confirm = std::string(v); }, nullptr},

    OptionSpec{"-stickers", "on|off", "the sticker layer: valence-2 graph on motifs, D <-> O switches (-run)",
               [](Options& o, std::string_view v) { o.stickers.enabled = parse_switch(v); },
               [](const Options& o) { return std::string(o.stickers.enabled ? "on" : "off"); }},
    MNEMO_REAL("-link-flat", "r_f: the sticker tether is flat up to this length (sigma)", stickers.link_flat),
    MNEMO_REAL("-link-nu", "nu: strength of the tether's wall, -nu ln(1 - x^2) beyond r_f (epsilon)",
               stickers.link_nu),
    MNEMO_REAL("-link-r0", "R_link: sticker tether length, and the range of an edge event (sigma)",
               stickers.link_r0),
    MNEMO_REAL("-well-center", "centre r_w of the sticker well w(r) (sigma)", stickers.well_center),
    MNEMO_REAL("-well-width", "width l_w of the sticker well w(r) (sigma)", stickers.well_width),
    MNEMO_REAL("-eps-dd", "well depth of a D-D edge (epsilon)", stickers.eps_dd),
    MNEMO_REAL("-eps-do", "well depth of a D-O edge (epsilon)", stickers.eps_do),
    MNEMO_REAL("-eps-oo", "well depth of an O-O edge before A_OO (epsilon)", stickers.eps_oo),
    MNEMO_REAL("-a0", "floor of the O-O orientation factor A_OO, in [0, 1]", stickers.a0),
    MNEMO_REAL("-g-bind", "offset g_bind of every edge (epsilon)", stickers.g_bind),
    MNEMO_REAL("-dg0", "cost of an O motif (epsilon)", stickers.dg0),
    MNEMO_REAL("-eps3", "bonus of an O-O-O triplet (epsilon)", stickers.eps3),
    MNEMO_REAL("-kappa-s", "bending of an O-O-O triplet, kappa_s (1 + e_ab . e_ac) (epsilon)", stickers.kappa_s),
    MNEMO_REAL("-sticker-delta", "regularisation of motif directions and sticker separations (sigma)",
               stickers.delta),
    MNEMO_REAL("-bond-rate", "attempt rate of making or breaking an edge, nu exp(-B / kT) (1 / tau0)",
               stickers.bond_rate),
    MNEMO_REAL("-switch-rate", "attempt rate of a D <-> O switch (1 / tau0)", stickers.switch_rate),
    // Stays out of arg.in while it is on, so runs of earlier versions still continue.
    OptionSpec{"-new-links", "on|off",
               "off: no edge forms during the run, edges only break; what the edges of the start carry on their own (-run)",
               [](Options& o, std::string_view v) { o.stickers.new_links = parse_switch(v); },
               [](const Options& o) { return o.stickers.new_links ? std::string() : std::string("off"); }},
    // Both stay out of arg.in when empty, so runs of earlier versions still continue.
    OptionSpec{"-forbid-links", "FILE",
               "pairs linked in this checkpoint may not link again once their edge has broken; every other pair links as "
               "usual (-run)",
               [](Options& o, std::string_view v) { o.forbid_links = std::string(v); },
               [](const Options& o) { return o.forbid_links; }},
    OptionSpec{"-only-links", "FILE",
               "a motif linked in this checkpoint may link only to its partners there; the other motifs link among "
               "themselves as usual (-run)",
               [](Options& o, std::string_view v) { o.only_links = std::string(v); },
               [](const Options& o) { return o.only_links; }},
    OptionSpec{"-out", "DIR", "output directory, created when missing (-run)",
               [](Options& o, std::string_view v) { o.out_dir = std::string(v); },
               [](const Options& o) { return o.out_dir; }},
};

#undef MNEMO_COMMAND
#undef MNEMO_COUNT
#undef MNEMO_REAL

}  // namespace

std::span<const OptionSpec> option_table() noexcept { return kOptions; }

const OptionSpec* find_option(std::string_view name) noexcept {
    for (const OptionSpec& spec : kOptions) {
        if (spec.name == name) {
            return &spec;
        }
    }
    return nullptr;
}

std::string_view command_option_name(Command command) noexcept {
    switch (command) {
    case Command::kInfo:
        return "-info";
    case Command::kBenchForces:
        return "-bench-forces";
    case Command::kRun:
        return "-run";
    case Command::kExport:
        return "-export";
    case Command::kAnalyze:
        return "-analyze";
    case Command::kValidate:
        return "-validate";
    case Command::kOrderSurvival:
        return "-order-survival";
    case Command::kOrderThresholds:
        return "-order-thresholds";
    case Command::kOrderEndpoints:
        return "-order-endpoints";
    case Command::kStrainResponse:
        return "-strain-response";
    case Command::kRiskRows:
        return "-risk-rows";
    case Command::kRiskFit:
        return "-risk-fit";
    case Command::kRiskScore:
        return "-risk-score";
    case Command::kNone:
        break;
    }
    return {};
}

bool is_command_option(std::string_view name) noexcept {
    for (const Command command : {Command::kInfo, Command::kBenchForces, Command::kRun}) {
        if (name == command_option_name(command)) {
            return true;
        }
    }
    return false;
}

}  // namespace mnemo::cli

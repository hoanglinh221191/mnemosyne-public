#include "cli/parse_arguments.hpp"

#include <cmath>
#include <format>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "cli/option_table.hpp"
#include "core/version.hpp"
#include "simd/isa.hpp"

namespace mnemo::cli {
namespace {

constexpr int kMaxNesting = 8;
constexpr std::string_view kWhitespace = " \t\r\n\v\f";

std::string lower_case(std::string_view text) {
    std::string out(text);
    for (char& c : out) {
        if (c >= 'A' && c <= 'Z') {
            c = static_cast<char>(c - 'A' + 'a');
        }
    }
    return out;
}

std::string_view trim(std::string_view text) {
    const std::size_t first = text.find_first_not_of(kWhitespace);
    if (first == std::string_view::npos) {
        return {};
    }
    const std::size_t last = text.find_last_not_of(kWhitespace);
    return text.substr(first, last - first + 1);
}

[[noreturn]] void fail(std::string_view where, std::string_view message) {
    throw std::invalid_argument(std::format("{}: {}", where, message));
}

std::string canonical_name(std::string name) {
    if (name == "-h" || name == "--help") {
        return "-help";
    }
    return name;
}

void apply_value(const OptionSpec& spec, std::string_view value, std::string_view where, Options& options) {
    try {
        spec.apply(options, value);
    } catch (const std::invalid_argument& error) {
        fail(where, std::format("{}: {}", spec.name, error.what()));
    }
}

void read_arg_file(const std::filesystem::path& path, Options& options, int depth);

void read_arg_text(std::string_view text, std::string_view source, Options& options, int depth) {
    if (text.starts_with("\xEF\xBB\xBF")) {
        text.remove_prefix(3);  // UTF-8 byte order mark
    }
    std::size_t line_number = 0;
    while (!text.empty()) {
        const std::size_t newline = text.find('\n');
        std::string_view line = text.substr(0, newline);
        text = newline == std::string_view::npos ? std::string_view{} : text.substr(newline + 1);
        ++line_number;
        if (const std::size_t hash = line.find('#'); hash != std::string_view::npos) {
            line = line.substr(0, hash);
        }
        line = trim(line);
        if (line.empty()) {
            continue;
        }

        const std::string where = std::format("{}:{}", source, line_number);
        const std::size_t equals = line.find('=');
        const std::string_view raw_name = trim(line.substr(0, equals));
        const bool has_value = equals != std::string_view::npos;
        const std::string_view value = has_value ? trim(line.substr(equals + 1)) : std::string_view{};
        if (!raw_name.starts_with('-')) {
            fail(where, std::format("'{}' is not an option; options start with '-'", line));
        }
        if (raw_name.find_first_of(kWhitespace) != std::string_view::npos) {
            fail(where, std::format("'{}': write one option per line as -option=value", line));
        }

        const std::string name = canonical_name(lower_case(raw_name));
        if (name == "-a") {
            if (value.empty()) {
                fail(where, "-a needs a file: -a=<path>");
            }
            if (depth >= kMaxNesting) {
                fail(where, "arg files are nested too deeply");
            }
            read_arg_file(std::filesystem::path(value), options, depth + 1);
            continue;
        }
        const OptionSpec* spec = find_option(name);
        if (spec == nullptr) {
            fail(where, std::format("unknown option {}", raw_name));
        }
        if (spec->takes_value()) {
            if (value.empty()) {
                fail(where, std::format("{} needs a value: {}=<{}>", spec->name, spec->name, spec->value_hint));
            }
            apply_value(*spec, value, where, options);
        } else {
            if (has_value) {
                fail(where, std::format("{} takes no value", spec->name));
            }
            spec->apply(options, {});
        }
    }
}

void read_arg_file(const std::filesystem::path& path, Options& options, int depth) {
    std::ifstream input(path, std::ios::binary);
    if (!input) {
        throw std::invalid_argument(std::format("cannot open arg file '{}'", path.string()));
    }
    std::ostringstream buffer;
    buffer << input.rdbuf();
    read_arg_text(buffer.str(), path.string(), options, depth);
}

}  // namespace

void apply_command_line(std::span<const std::string_view> arguments, Options& options) {
    constexpr std::string_view where = "command line";
    for (std::size_t k = 0; k < arguments.size(); ++k) {
        const std::string_view token = arguments[k];
        std::string name;
        if (token.starts_with('-')) {
            if (token.find('=') != std::string_view::npos) {
                fail(where, std::format("'{}': write -option value here; -option=value belongs in arg.in", token));
            }
            name = canonical_name(lower_case(token));
        } else {
            // A bare word is a command without its dash, as in PROMETHEUS ("bench-forces").
            name = canonical_name("-" + lower_case(token));
            if (!is_command_option(name) && name != "-help") {
                fail(where, std::format("unexpected argument '{}'", token));
            }
        }

        if (name == "-a") {
            if (k + 1 >= arguments.size()) {
                fail(where, "-a needs a file");
            }
            read_arg_file(std::filesystem::path(arguments[++k]), options, 1);
            continue;
        }
        const OptionSpec* spec = find_option(name);
        if (spec == nullptr) {
            fail(where, std::format("unknown option {}", token));
        }
        if (spec->takes_value()) {
            if (k + 1 >= arguments.size()) {
                fail(where, std::format("{} needs a value", spec->name));
            }
            apply_value(*spec, arguments[++k], where, options);
        } else {
            spec->apply(options, {});
        }
    }
}

void apply_arg_file(const std::filesystem::path& path, Options& options) { read_arg_file(path, options, 1); }

void apply_arg_text(std::string_view text, std::string_view source, Options& options) {
    read_arg_text(text, source, options, 1);
}

void validate(const Options& options) {
    const auto require = [](bool condition, std::string_view option, std::string_view rule) {
        if (!condition) {
            throw std::invalid_argument(std::format("{} {}", option, rule));
        }
    };
    const SystemOptions& system = options.system;
    const forces::ForceFieldParams& field = options.force_field;

    require(options.simd == "auto" || options.simd == "all" || simd::parse_isa(options.simd).has_value(), "-simd",
            "must be auto, scalar, avx, avx2, avx512 or all");
    require(options.simd != "all" || options.command == Command::kBenchForces, "-simd=all",
            "is only for -bench-forces");
    require(options.threads >= 1, "-threads", "must be at least 1");
    require(options.evaluations >= 1, "-evals", "must be at least 1");

    require(system.chains >= 1, "-chains", "must be at least 1");
    require(system.beads_per_chain >= 3, "-beads-per-chain", "must be at least 3");
    require(system.motifs_per_chain == 0 || system.motif_length >= 2, "-motif-length", "must be at least 2");
    require(system.motifs_per_chain == 0 || system.motifs_per_chain <= system.beads_per_chain / system.motif_length,
            "-motifs-per-chain", "times -motif-length must not exceed -beads-per-chain");
    require(system.density > 0.0, "-density", "must be positive");
    require(system.box_ratio > 0.0, "-box-ratio", "must be positive");
    require(system.slab_density > 0.0, "-slab-density", "must be positive");
    require(system.jitter >= 0.0, "-jitter", "must be non-negative");

    require(field.wca.epsilon >= 0.0, "-wca-epsilon", "must be non-negative");
    require(field.wca.sigma > 0.0, "-wca-sigma", "must be positive");
    require(field.fene.k >= 0.0, "-fene-k", "must be non-negative");
    require(field.fene.r0 > 0.0, "-fene-r0", "must be positive");
    require(field.bend.delta >= 0.0, "-bend-delta", "must be non-negative");
    require(field.neighbor_skin >= 0.0, "-skin", "must be non-negative");
    require(field.attraction.lambda >= 0.0, "-attraction", "must be non-negative");
    require(field.attraction.lambda == 0.0 || field.attraction.cutoff > forces::wca_cutoff(field.wca),
            "-attraction-cutoff", "must lie beyond the WCA core, 2^(1/6) -wca-sigma");

    const md::IntegratorParams& integrator = options.integrator;
    require(integrator.dt > 0.0, "-dt", "must be positive");
    require(integrator.kt > 0.0, "-kt", "must be positive");
    require(integrator.gamma >= 0.0, "-gamma", "must be non-negative");
    require(integrator.dpd_cutoff > 0.0, "-dpd-cutoff", "must be positive");
    require(integrator.zone_gamma >= 0.0, "-zone-gamma", "must be non-negative");
    require(integrator.zone_gamma == 0.0 || integrator.zone_depth >= 0.0, "-zone-depth", "must be non-negative");
    require(integrator.zone_gamma == 0.0 || integrator.zone_half > integrator.zone_depth, "-zone-half",
            "must exceed -zone-depth when -zone-gamma is on");
    require(options.thermo_every >= 1, "-thermo-every", "must be at least 1");
    require(options.traj_quantum > 0.0, "-traj-quantum", "must be positive");
    require(options.velocity_quantum > 0.0, "-velocity-quantum", "must be positive");
    require(options.max_hours >= 0.0, "-max-hours", "must be non-negative");
    require(options.strain.axis >= 0 && options.strain.axis <= 2, "-strain-axis", "must be x, y or z");
    require(std::abs(options.strain.hencky) <= 0.5, "-strain-hencky", "must lie in [-0.5, 0.5]");
    require(!options.strain.active() || options.command == Command::kRun, "-strain-hencky", "belongs to -run");
    require(!options.strain.active() || !options.from.empty() || options.continue_run, "-strain-hencky",
            "needs -from: a step strain deforms the checkpoint a new run starts from");
    require(options.forbid_links.empty() || (options.stickers.enabled && options.command == Command::kRun),
            "-forbid-links", "belongs to a -run with stickers");
    require(options.only_links.empty() || (options.stickers.enabled && options.command == Command::kRun),
            "-only-links", "belongs to a -run with stickers");
    require(!options.out_dir.empty(), "-out", "must not be empty");
    require(options.command != Command::kExport || !options.export_path.empty(), "-export", "needs a file");
    require(options.command != Command::kAnalyze || !options.analyze_dir.empty(), "-analyze", "needs a run directory");
    require(options.msd_origins >= 1, "-msd-origins", "must be at least 1");
    require(options.validate_scale >= 0.0, "-validate-scale", "must be non-negative");
    require(options.validate_seed <= 1000000000000ULL, "-validate-seed", "must be at most 10^12");
    require(options.order_radius > 0.0, "-order-radius", "must be positive");
    require(options.profile_bin > 0.0, "-profile-bin", "must be positive");
    require(options.dense_window >= 0.0, "-dense-window", "must be non-negative");
    require(options.dilute_window >= 0.0, "-dilute-window", "must be non-negative");
    require(options.stress_skip >= 0.0, "-stress-skip", "must be non-negative");
    require(options.stress_lag >= 0.0, "-stress-lag", "must be non-negative");
    require(options.order_contact >= 0.0, "-order-contact", "must be non-negative");
    require(options.order_angle >= 0.0 && options.order_angle <= 90.0, "-order-angle", "must lie in [0, 90]");
    require(options.order_size != 1, "-order-size", "must be 0 or at least 2");
    require(options.order_q >= 0.0 && options.order_q <= 2.0 / 3.0, "-order-q",
            "must lie in [0, 2/3], where lambda_max of Q lies");
    require(options.order_persist >= 0.0, "-order-persist", "must be non-negative");
    require(options.order_horizon >= 0.0, "-order-horizon", "must be non-negative");
    require(options.command != Command::kOrderSurvival || !options.order_runs.empty(), "-order-survival",
            "needs a directory of runs or a file that lists them");
    require(options.command != Command::kOrderThresholds || !options.order_runs.empty(), "-order-thresholds",
            "needs a directory of runs or a file that lists them");
    require(options.command != Command::kOrderSurvival || options.order_size >= 2, "-order-survival",
            "needs -order-size, the n_c fixed on a control");
    const bool components = options.order_object == OrderObject::kComponent;
    require(!components || options.order_q == 0.0, "-order-q",
            "applies to aligned clusters: an O-O component passes by the null of its Pbar2");
    require(!components || options.order_shuffles >= 1, "-order-shuffles",
            "must be at least 1 with -order-object component: the orientation test needs the null");
    require(options.command != Command::kOrderThresholds || !components, "-order-thresholds",
            "sets the thresholds of aligned clusters; the endpoint on O-O components is chosen by -order-endpoints");
    require(options.command != Command::kOrderEndpoints || !options.order_runs.empty(), "-order-endpoints",
            "needs a directory of model runs or a file that lists them");
    require(options.command != Command::kOrderEndpoints || !options.order_negatives.empty(), "-order-endpoints",
            "needs -order-negatives, the matched-control runs");
    require(options.command != Command::kOrderEndpoints || std::isfinite(options.order_bend_cost), "-order-endpoints",
            "needs -order-bend-cost, the cost of an isolated O motif beyond dg0");
    require(options.command != Command::kOrderEndpoints || options.order_shuffles >= 1, "-order-shuffles",
            "must be at least 1 for -order-endpoints: the orientation test needs the null");
    require(options.order_operating.empty() || options.command == Command::kOrderEndpoints, "-order-operating",
            "belongs to -order-endpoints");
    require(options.command != Command::kStrainResponse || !options.strain_pairs.empty(), "-strain-response",
            "needs a file that lists the pairs of branches");

    const stickers::StickerParams& sticker = options.stickers;
    require(sticker.link_r0 > 0.0, "-link-r0", "must be positive");
    require(sticker.link_flat >= 0.0 && sticker.link_flat < sticker.link_r0, "-link-flat",
            "must lie in [0, -link-r0)");
    require(sticker.link_nu > 0.0, "-link-nu", "must be positive");
    require(sticker.well_width > 0.0, "-well-width", "must be positive");
    require(sticker.a0 >= 0.0 && sticker.a0 <= 1.0, "-a0", "must lie in [0, 1]");
    require(sticker.delta >= 0.0, "-sticker-delta", "must be non-negative");
    require(sticker.bond_rate >= 0.0, "-bond-rate", "must be non-negative");
    require(sticker.switch_rate >= 0.0, "-switch-rate", "must be non-negative");

    const RiskOptions& risk = options.risk;
    const bool risk_command = options.command == Command::kRiskRows || options.command == Command::kRiskFit ||
                              options.command == Command::kRiskScore;
    require(!risk_command || !risk.input.empty(), command_option_name(options.command),
            "needs a directory or a file that lists the runs or rows files");
    bool ages_ok = !risk.ages.empty() && risk.ages.size() <= 255;
    for (const double age : risk.ages) {
        ages_ok = ages_ok && age > 0.0;
    }
    require(ages_ok, "-risk-ages", "needs between 1 and 255 positive ages");
    require(risk.half > 0.0, "-risk-half", "must be positive");
    require(risk.horizon > 0.0, "-risk-horizon", "must be positive");
    bool weights_ok = !risk.weights.empty() && risk.weights.size() <= 255;
    for (const double w : risk.weights) {
        weights_ok = weights_ok && w > 0.0;
    }
    require(weights_ok, "-risk-w", "needs between 1 and 255 positive conductances");
    require(risk.rmin >= 0.0, "-risk-rmin", "must be non-negative");
    require(options.command != Command::kRiskScore || !risk.coef.empty(), "-risk-score",
            "needs -risk-coef, the coefficient file of -risk-fit");
    require(risk.boot > 0, "-boot", "must be positive");
}

std::string format_arg_file(const Options& options) {
    std::string text = std::format("# MNEMOSYNE {} arg.in\n", kVersion);
    if (options.command != Command::kNone) {
        text += std::format("{}\n", command_option_name(options.command));
    }
    for (const OptionSpec& spec : option_table()) {
        if (spec.format == nullptr) {
            continue;
        }
        // An empty value (no -from) cannot be read back, and means the default anyway.
        if (const std::string value = spec.format(options); !value.empty()) {
            text += std::format("{}={}\n", spec.name, value);
        }
    }
    return text;
}

std::string usage() {
    std::string text = std::format(
        "MNEMOSYNE {} - bead-spring MD with reactive stickers\n"
        "\n"
        "Usage:\n"
        "  mnemo -a arg.in                     read options from a file: one -option=value per line, # comments\n"
        "  mnemo                               the same with ./arg.in\n"
        "  mnemo -bench-forces -threads 4      options on the command line take the form -option value\n"
        "\n"
        "Options, written as in arg.in (later options override earlier ones):\n",
        kVersion);
    for (const OptionSpec& spec : option_table()) {
        const std::string form =
            spec.takes_value() ? std::format("{}=<{}>", spec.name, spec.value_hint) : std::string(spec.name);
        text += std::format("  {:<38} {}\n", form, spec.help);
    }
    text += std::format("  {:<38} {}\n", "-a=<file>", "read another arg file at this point");
    return text;
}

}  // namespace mnemo::cli

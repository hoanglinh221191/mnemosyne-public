// -validate: the P0 tests T4-T6 of plan v02 and the time-step test, from reference integrals computed here
// to replicas run here (each through the same run_md as -run) and their comparison in report.md.

#include <chrono>
#include <exception>
#include <filesystem>
#include <format>
#include <fstream>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "app/commands.hpp"
#include "cli/parse_arguments.hpp"
#include "core/version.hpp"
#include "io/lock.hpp"
#include "validate/cases.hpp"
#include "validate/check_ladders.hpp"
#include "validate/check_pairs.hpp"
#include "validate/check_step.hpp"
#include "validate/jobs.hpp"
#include "validate/report.hpp"

namespace mnemo::app {
namespace {

std::set<std::string> chosen_tests(const std::string& text) {
    std::set<std::string> tests;
    std::stringstream list(text);
    std::string name;
    while (std::getline(list, name, ',')) {
        if (name == "all") {
            tests.insert({"t4", "t5", "t6", "dt"});
        } else if (name == "t4" || name == "t5" || name == "t6" || name == "dt") {
            tests.insert(name);
        } else if (!name.empty()) {
            throw std::invalid_argument(std::format("-validate: '{}' is not t4, t5, t6, dt or all", name));
        }
    }
    if (tests.empty()) {
        throw std::invalid_argument("-validate needs t4, t5, t6, dt or all");
    }
    return tests;
}

std::string file_text(const std::filesystem::path& path) {
    std::ifstream in(path);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

// The first line of a stamp, or `missing` when there is no stamp.
std::string stamp_line(const std::filesystem::path& path, std::string missing) {
    if (!std::filesystem::exists(path)) {
        return missing;
    }
    std::ifstream in(path);
    std::string line;
    std::getline(in, line);
    return line;
}

// Runs in a validation directory continue only with what they started with. `text` is this validation's value;
// a directory without the stamp holds runs made before it existed, with `before_stamp`, or none when it has no
// runs at all.
void check_stamp(const std::filesystem::path& out, std::string_view name, std::string_view what,
                 const std::string& text, bool had_runs, const std::string& before_stamp) {
    const std::filesystem::path stamp = out / name;
    const std::string before = std::filesystem::exists(stamp) ? file_text(stamp) : had_runs ? before_stamp : text;
    if (before != text) {
        throw std::runtime_error(std::format("{} holds runs with another {} ({}); use the same or another -out",
                                             out.string(), what, name));
    }
    std::ofstream(stamp) << text;
}

// The attraction the runs of a validation directory were made with: "0" for none, otherwise lambda and r_c.
std::string attraction_text(const forces::AttractionParams& attraction) {
    return attraction.lambda == 0.0 ? std::string("0")
                                    : std::format("{:.17g} {:.17g}", attraction.lambda, attraction.cutoff);
}

// The model of the time-step test as its runs' arg.in has it, without what changes from run to run (seed,
// directory) or may change on -continue (-simd), and without comments.
std::string step_model_text(const validate::StepTest& test) {
    cli::Options o = test.melt;
    o.seed = 0;
    o.out_dir = ".";
    o.simd = "auto";
    std::stringstream lines(cli::format_arg_file(o));
    std::string text;
    std::string line;
    while (std::getline(lines, line)) {
        if (!line.empty() && line.front() != '#') {
            text += line + "\n";
        }
    }
    return text;
}

// criterion -> verdict of a finished validation (its verdicts.csv, as ReportTable writes it).
std::map<std::string, std::string> read_verdicts(const std::filesystem::path& path) {
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error(std::format("-validate-confirm: cannot read {}", path.string()));
    }
    std::map<std::string, std::string> verdicts;
    std::string line;
    std::getline(in, line);  // the header
    while (std::getline(in, line)) {
        std::size_t comma = line.find(',');
        std::string name = line.substr(0, comma);
        if (!line.empty() && line.front() == '"') {
            const std::size_t close = line.find('"', 1);
            name = line.substr(1, close - 1);
            comma = close + 1;
        }
        if (comma < line.size()) {
            verdicts[name] = line.substr(comma + 1);
        }
    }
    return verdicts;
}

}  // namespace

int run_validate(const cli::Options& options) {
    const std::filesystem::path out(options.out_dir);
    std::filesystem::create_directories(out);
    const io::DirectoryLock lock(out);
    validate::ValidationLog log(out / "validate.log");
    const std::set<std::string> tests = chosen_tests(options.validate_tests);
    const double scale = options.validate_scale;
    const bool with_runs = scale > 0.0;
    const forces::AttractionParams& attraction = options.force_field.attraction;
    const std::uint64_t seed_offset = validate::kSeedStride * options.validate_seed;

    // A FAIL counts only when a validation with another -validate-seed fails it too.
    const std::filesystem::path confirm(options.validate_confirm);
    std::map<std::string, std::string> confirming;
    std::string confirm_seed;
    if (!confirm.empty()) {
        confirm_seed = stamp_line(confirm / "validate_seed.txt", "0");
        if (confirm_seed == std::to_string(options.validate_seed)) {
            throw std::runtime_error(std::format("-validate-confirm {} has the same -validate-seed {}: a repeat needs "
                                                 "another one",
                                                 confirm.string(), confirm_seed));
        }
        if (stamp_line(confirm / "validate_scale.txt", "") != std::format("{:.17g}", scale) ||
            stamp_line(confirm / "validate_attraction.txt", "0") != attraction_text(attraction)) {
            throw std::runtime_error(std::format("-validate-confirm {} has another -validate-scale or -attraction",
                                                 confirm.string()));
        }
        confirming = read_verdicts(confirm / "verdicts.csv");
    }

    std::optional<validate::StepTest> time_step;
    if (tests.contains("dt")) {
        time_step = validate::step_test(scale, options);
        time_step->seed_offset = seed_offset;
    }
    if (with_runs) {
        const bool had_runs = std::filesystem::exists(out / "validate_scale.txt");
        check_stamp(out, "validate_scale.txt", "-validate-scale", std::format("{:.17g}\n", scale), had_runs, "");
        check_stamp(out, "validate_attraction.txt", "-attraction", attraction_text(attraction) + "\n", had_runs,
                    "0\n");
        check_stamp(out, "validate_seed.txt", "-validate-seed", std::format("{}\n", options.validate_seed), had_runs,
                    "0\n");
        if (time_step) {
            // Time-step runs made before this stamp ran the code's default model with the directory's attraction.
            cli::Options defaults;
            defaults.force_field.attraction = attraction;
            check_stamp(out, "validate_dt.txt", "time-step model", step_model_text(*time_step),
                        std::filesystem::exists(out / "runs" / "dt"),
                        step_model_text(validate::step_test(scale, defaults)));
        }
    }
    std::string chosen;
    for (const std::string& name : tests) {
        chosen += (chosen.empty() ? "" : ",") + name;
    }
    const std::string with_attraction =
        attraction.lambda == 0.0 ? std::string()
                                 : std::format(" -attraction {} -attraction-cutoff {}", attraction.lambda,
                                               attraction.cutoff);
    log.line(std::format("# MNEMOSYNE {} -validate {} -validate-scale {}{} -validate-seed {}{} -threads {}{}", kVersion,
                         chosen, scale, with_attraction, options.validate_seed,
                         confirm.empty() ? std::string() : " -validate-confirm " + confirm.string(), options.threads,
                         with_runs ? "" : " (references only)"));

    const auto begin = std::chrono::steady_clock::now();
    std::optional<validate::PairCheck> pairs;
    std::optional<validate::LadderCheck> ordered;
    std::optional<validate::LadderCheck> control;
    std::optional<validate::StepCheck> step;
    // -simd reaches every run, like the attraction (the runs' other options are the tests' own), and
    // -validate-seed every seed.
    const auto prepared = [&](validate::RunSet& runs) {
        runs.options.simd = options.simd;
        runs.seed_offset = seed_offset;
    };
    const auto prepared_ladders = [&](validate::LadderTest test) {
        for (validate::LadderCase& density : test.densities) {
            prepared(density.runs);
        }
        return test;
    };
    if (tests.contains("t4")) {
        std::vector<validate::PairCase> cases = validate::pair_cases(scale, attraction);
        for (validate::PairCase& pair : cases) {
            prepared(pair.runs);
        }
        pairs.emplace(std::move(cases), options.threads, log);
    }
    if (tests.contains("t5")) {
        ordered.emplace(prepared_ladders(validate::ordered_ladder_test(scale, attraction)), options.threads, log);
    }
    if (tests.contains("t6")) {
        control.emplace(prepared_ladders(validate::control_ladder_test(scale, attraction)), options.threads, log);
    }
    if (time_step) {
        step.emplace(std::move(*time_step));
    }

    std::vector<std::string> failed_jobs;
    if (with_runs) {
        std::vector<validate::Job> jobs;
        const auto take = [&](std::vector<validate::Job> more) {
            for (validate::Job& job : more) {
                jobs.push_back(std::move(job));
            }
        };
        if (pairs) {
            take(pairs->jobs(out, log));
        }
        if (ordered) {
            take(ordered->jobs(out, log));
        }
        if (control) {
            take(control->jobs(out, log));
        }
        if (step) {
            take(step->jobs(out, log));
        }
        log.line(std::format("# {} jobs on {} thread(s)", jobs.size(), options.threads));
        failed_jobs = validate::run_jobs(std::move(jobs), options.threads, log);
    }

    std::string body;
    std::vector<std::pair<std::string, validate::Verdict>> verdicts;
    std::size_t failed_analyses = 0;
    const auto analyze = [&](std::string_view name, const auto& check) {
        try {
            validate::CheckResult result = check();
            body += result.markdown;
            verdicts.insert(verdicts.end(), result.verdicts.begin(), result.verdicts.end());
        } catch (const std::exception& error) {
            body += std::format("## {}\n\nThe analysis failed: {}\n\n", name, error.what());
            ++failed_analyses;
            log.line(std::format("# {} analysis FAILED: {}", name, error.what()));
        }
    };
    if (pairs) {
        analyze("T4", [&] { return pairs->analyze(out, with_runs); });
    }
    if (ordered) {
        analyze("T5", [&] { return ordered->analyze(out, with_runs); });
    }
    if (control) {
        analyze("T6", [&] { return control->analyze(out, with_runs); });
    }
    if (ordered && control && with_runs && ordered->straightness().units() > 0 &&
        control->straightness().units() > 0) {
        analyze("T6 against T5", [&] {
            return validate::contrast_control_with_ordered(control->straightness(), ordered->straightness());
        });
    }
    if (step) {
        analyze("Time step", [&] { return step->analyze(out, with_runs); });
    }

    // The repeat rule: a FAIL of this validation is confirmed only by a FAIL of the same criterion in the
    // -validate-confirm directory; one that fails in a single validation needs another repeat.
    std::size_t confirmed = 0;
    std::size_t unconfirmed = 0;
    validate::ReportTable summary({"criterion", "verdict", "repeat"});
    validate::ReportTable verdict_table({"criterion", "verdict"});
    for (const auto& [name, verdict] : verdicts) {
        const std::string text(validate::verdict_name(verdict));
        const auto other = confirming.find(name);
        const bool other_failed = other != confirming.end() && other->second == "FAIL";
        std::string repeat;
        if (verdict == validate::Verdict::kFail && other_failed) {
            repeat = std::format("confirmed by {}", confirm.string());
            ++confirmed;
        } else if (verdict == validate::Verdict::kFail) {
            repeat = confirm.empty() ? std::string("unconfirmed: repeat with another -validate-seed")
                                     : std::format("unconfirmed: {} in {}",
                                                   other == confirming.end() ? std::string("absent") : other->second,
                                                   confirm.string());
            ++unconfirmed;
        } else if (other_failed) {
            repeat = std::format("the FAIL of {} is not repeated", confirm.string());
        }
        summary.row({name, text, repeat});
        verdict_table.row({name, text});
    }
    verdict_table.write_csv(out / "verdicts.csv");
    const std::size_t hard_failures = failed_jobs.size() + failed_analyses + confirmed;

    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
    const std::string model =
        attraction.lambda == 0.0
            ? std::string("WCA without the attraction (model v02)")
            : std::format("WCA with the attraction lambda = {}, r_c = {} sigma", attraction.lambda, attraction.cutoff);
    const std::string repeat_of =
        confirm.empty() ? std::string()
                        : std::format("; repeat of {} (-validate-seed {})", confirm.string(), confirm_seed);
    std::string report = std::format(
        "# MNEMOSYNE validation\n\nmnemo {}; tests {}; run length scale {}{}; backbone {}; -validate-seed {}{}; "
        "{:.0f} s.\n\n",
        kVersion, chosen, scale, with_runs ? "" : " (references only, no runs)", model, options.validate_seed,
        repeat_of, seconds);
    if (!failed_jobs.empty()) {
        report += "Jobs that failed (see validate.log):";
        for (const std::string& label : failed_jobs) {
            report += " " + label;
        }
        report += "\n\n";
    }
    report += std::format(
        "## Summary\n\n{} confirmed FAIL(s), {} unconfirmed. A FAIL counts when the same criterion fails in a "
        "validation with another -validate-seed (-validate-confirm). Underpowered: the interval is wider than the "
        "tolerance, so the criterion is reported, not judged.\n\n",
        confirmed, unconfirmed);
    report += summary.markdown() + "\n" + body;
    std::ofstream(out / "report.md") << report;
    for (const auto& [name, verdict] : verdicts) {
        log.line(std::format("{:<60} {}", name, validate::verdict_name(verdict)));
    }
    log.line(std::format("# report: {}; {} failed job(s) or analyses, {} confirmed FAIL(s), {} unconfirmed",
                         (out / "report.md").string(), failed_jobs.size() + failed_analyses, confirmed, unconfirmed));
    if (hard_failures > 0) {
        return 1;
    }
    return unconfirmed > 0 ? 2 : 0;
}

}  // namespace mnemo::app

#include <cmath>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "cli/options.hpp"
#include "cli/parse_arguments.hpp"
#include "test_framework.hpp"

namespace mnemo {
namespace {

cli::Options from_text(std::string_view text) {
    cli::Options options;
    cli::apply_arg_text(text, "test.in", options);
    return options;
}

cli::Options from_command_line(std::vector<std::string_view> arguments) {
    cli::Options options;
    cli::apply_command_line(arguments, options);
    return options;
}

std::string message_of(std::string_view text) {
    try {
        (void)from_text(text);
    } catch (const std::invalid_argument& error) {
        return error.what();
    }
    return {};
}

}  // namespace

MNEMO_TEST(arg_file_sets_options) {
    const cli::Options options = from_text(
        "# a comment line\n"
        "-bench-forces\n"
        "\n"
        "-Threads=4\r\n"
        "-simd=AVX2   # trailing comment\n"
        "-density = 0.8\n"
        "-kappa-o=5.5\n"
        "-seed=18446744073709551615\n");
    CHECK(options.command == cli::Command::kBenchForces);
    CHECK(options.threads == 4);
    CHECK(options.simd == "avx2");
    CHECK(options.system.density == 0.8);
    CHECK(options.force_field.bend.kappa_o == 5.5);
    CHECK(options.seed == 18446744073709551615ULL);
}

MNEMO_TEST(later_options_win) {
    CHECK(from_text("-threads=2\n-threads=5\n").threads == 5);
}

MNEMO_TEST(arg_file_errors_name_the_line) {
    CHECK(message_of("-threads=2\n-no-such-option=3\n").find("test.in:2") != std::string::npos);
    CHECK(message_of("-threads 4\n").find("-option=value") != std::string::npos);
    CHECK(message_of("-threads=four\n").find("non-negative integer") != std::string::npos);
    CHECK(message_of("-density=\n").find("needs a value") != std::string::npos);
    CHECK(message_of("-bench-forces=1\n").find("takes no value") != std::string::npos);
    CHECK(message_of("threads=4\n").find("start with '-'") != std::string::npos);
}

MNEMO_TEST(command_line_takes_option_value_pairs) {
    const cli::Options options = from_command_line({"bench-forces", "-threads", "3", "-evals", "10", "-simd", "scalar"});
    CHECK(options.command == cli::Command::kBenchForces);
    CHECK(options.threads == 3);
    CHECK(options.evaluations == 10);
    CHECK(options.simd == "scalar");
    CHECK_THROWS((void)from_command_line({"-threads=3"}), std::invalid_argument);
    CHECK_THROWS((void)from_command_line({"-threads"}), std::invalid_argument);
    CHECK_THROWS((void)from_command_line({"stray"}), std::invalid_argument);
}

MNEMO_TEST(command_line_reads_an_arg_file_in_order) {
    const std::filesystem::path path = std::filesystem::temp_directory_path() / "mnemo_test_arg.in";
    {
        std::ofstream file(path);
        file << "-bench-forces\n-threads=2\n-evals=7\n";
    }
    const std::string path_text = path.string();
    const cli::Options options = from_command_line({"-a", path_text, "-threads", "6"});
    std::filesystem::remove(path);
    CHECK(options.command == cli::Command::kBenchForces);
    CHECK(options.threads == 6);
    CHECK(options.evaluations == 7);
}

MNEMO_TEST(formatted_arg_file_reproduces_the_options) {
    cli::Options options;
    options.command = cli::Command::kBenchForces;
    options.threads = 3;
    options.simd = "avx";
    options.system.density = 0.7123456789012345;
    options.force_field.bend.delta = 0.25;
    options.force_field.fene.k = 31.5;
    options.system.start = cli::Start::kGas;
    options.system.start_motif_state = 1;
    const cli::Options again = from_text(cli::format_arg_file(options));
    CHECK(again.command == options.command);
    CHECK(again.threads == options.threads);
    CHECK(again.simd == options.simd);
    CHECK(again.system.density == options.system.density);
    CHECK(again.force_field.bend.delta == options.force_field.bend.delta);
    CHECK(again.force_field.fene.k == options.force_field.fene.k);
    CHECK(again.system.start == cli::Start::kGas);
    CHECK(again.system.start_motif_state == 1);
}

MNEMO_TEST(attraction_options_round_trip_and_stay_out_while_off) {
    cli::Options options;
    options.command = cli::Command::kInfo;
    options.force_field.attraction = {.lambda = 0.35, .cutoff = 2.25};
    const cli::Options again = from_text(cli::format_arg_file(options));
    CHECK(again.force_field.attraction.lambda == 0.35);
    CHECK(again.force_field.attraction.cutoff == 2.25);
    // With the attraction off, arg.in reads as before the options existed, so -continue still takes older runs.
    CHECK(cli::format_arg_file(cli::Options{}).find("-attraction") == std::string::npos);
    const auto complaint = [](const cli::Options& o) -> std::string {
        try {
            cli::validate(o);
        } catch (const std::invalid_argument& error) {
            return error.what();
        }
        return {};
    };
    CHECK(complaint(options).empty());
    options.force_field.attraction.cutoff = 1.1;  // inside the WCA core, 2^(1/6)
    CHECK(complaint(options).starts_with("-attraction-cutoff"));
    options.force_field.attraction = {.lambda = -0.1, .cutoff = 2.5};
    CHECK(complaint(options).starts_with("-attraction "));
}

MNEMO_TEST(start_options_take_their_words) {
    CHECK(from_text("-start=Gas\n").system.start == cli::Start::kGas);
    CHECK(from_text("-start=gas\n-start=lattice\n").system.start == cli::Start::kLattice);
    CHECK(from_text("-start-motifs=O\n").system.start_motif_state == 1);
    CHECK(from_text("-start-motifs=d\n").system.start_motif_state == 0);
    CHECK(message_of("-start=fluid\n").find("lattice, gas, slab or drop") != std::string::npos);
    CHECK(message_of("-start-motifs=1\n").find("d or o") != std::string::npos);
}

MNEMO_TEST(order_options_parse_and_validate) {
    const cli::Options options = from_command_line(
        {"-order-survival", "runs", "-order-size", "6", "-order-q", "0.45", "-order-persist", "200", "-order-quench",
         "10", "-order-angle", "25", "-order-contact", "1.4", "-order-shuffles", "50", "-order-horizon", "900"});
    CHECK(options.command == cli::Command::kOrderSurvival && options.order_runs == "runs");
    CHECK(options.order_size == 6 && options.order_q == 0.45 && options.order_persist == 200.0);
    CHECK(options.order_quench == 10.0 && options.order_angle == 25.0 && options.order_contact == 1.4);
    CHECK(options.order_shuffles == 50 && options.order_horizon == 900.0);
    CHECK(std::isnan(cli::Options{}.order_quench));  // unset: the start of each run
    const auto complaint = [](const cli::Options& o) -> std::string {
        try {
            cli::validate(o);
        } catch (const std::invalid_argument& error) {
            return error.what();
        }
        return {};
    };
    CHECK(complaint(options).empty());
    cli::Options bad = options;
    bad.order_size = 1;
    CHECK(complaint(bad).starts_with("-order-size"));
    bad = options;
    bad.order_q = 0.7;  // above 2/3, where lambda_max of Q ends
    CHECK(complaint(bad).starts_with("-order-q"));
    bad = options;
    bad.order_angle = 95.0;
    CHECK(complaint(bad).starts_with("-order-angle"));
    bad = options;
    bad.order_size = 0;  // -order-survival needs the n_c of a control
    CHECK(complaint(bad).starts_with("-order-survival"));
    // Analysis options stay out of the arg.in a run writes, and so does -max-hours, which -continue may change.
    cli::Options run = options;
    run.command = cli::Command::kRun;
    run.max_hours = 7.5;
    CHECK(cli::format_arg_file(run).find("-order") == std::string::npos);
    CHECK(cli::format_arg_file(run).find("-max-hours") == std::string::npos);
    CHECK(from_command_line({"-run", "-max-hours", "7.5"}).max_hours == 7.5);
    run.max_hours = -1.0;
    CHECK(complaint(run).starts_with("-max-hours"));
    const cli::Options thresholds = from_command_line({"-order-thresholds", "control"});
    CHECK(thresholds.command == cli::Command::kOrderThresholds && thresholds.order_runs == "control");
    CHECK(complaint(thresholds).empty());  // n_c is what it derives, so it needs no -order-size
}

MNEMO_TEST(validate_seed_options_parse) {
    // -validate-seed and -validate-confirm configure -validate and stay out of the arg.in of its runs.
    const cli::Options options = from_command_line(
        {"-validate", "dt", "-validate-seed", "3", "-validate-confirm", "first", "-out", "second"});
    CHECK(options.command == cli::Command::kValidate && options.validate_seed == 3 && options.validate_confirm == "first");
    cli::validate(options);
    cli::Options run = options;
    run.command = cli::Command::kRun;
    CHECK(cli::format_arg_file(run).find("-validate") == std::string::npos);
    cli::Options bad = options;
    bad.validate_seed = 2000000000000ULL;
    CHECK_THROWS(cli::validate(bad), std::invalid_argument);
}

MNEMO_TEST(validation_names_the_option) {
    cli::Options options;
    options.command = cli::Command::kInfo;
    options.simd = "all";
    CHECK_THROWS(cli::validate(options), std::invalid_argument);
    options.simd = "auto";
    options.system.motifs_per_chain = 9;
    try {
        cli::validate(options);
        CHECK(false);
    } catch (const std::invalid_argument& error) {
        CHECK(std::string_view(error.what()).find("-motifs-per-chain") != std::string_view::npos);
    }
}

}  // namespace mnemo

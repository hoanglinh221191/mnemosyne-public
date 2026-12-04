#include <cstdio>
#include <exception>
#include <filesystem>
#include <string_view>
#include <vector>

#include "app/commands.hpp"
#include "cli/options.hpp"
#include "cli/parse_arguments.hpp"
#include "core/output.hpp"

int main(int argc, char** argv) {
    using namespace mnemo;
    try {
        cli::Options options;
        std::vector<std::string_view> arguments;
        for (int k = 1; k < argc; ++k) {
            arguments.emplace_back(argv[k]);
        }
        if (arguments.empty()) {
            if (!std::filesystem::exists("arg.in")) {
                print_text(stdout, cli::usage());
                return 0;
            }
            cli::apply_arg_file("arg.in", options);
        } else {
            cli::apply_command_line(arguments, options);
        }
        if (options.help || options.command == cli::Command::kNone) {
            print_text(stdout, cli::usage());
            return 0;
        }
        cli::validate(options);
        switch (options.command) {
        case cli::Command::kInfo:
            return app::run_info(options);
        case cli::Command::kBenchForces:
            return app::run_bench_forces(options);
        case cli::Command::kRun:
            return app::run_md(options);
        case cli::Command::kExport:
            return app::run_export(options);
        case cli::Command::kAnalyze:
            return app::run_analyze(options);
        case cli::Command::kValidate:
            return app::run_validate(options);
        case cli::Command::kOrderSurvival:
            return app::run_order_survival(options);
        case cli::Command::kOrderThresholds:
            return app::run_order_thresholds(options);
        case cli::Command::kOrderEndpoints:
            return app::run_order_endpoints(options);
        case cli::Command::kStrainResponse:
            return app::run_strain_response(options);
        case cli::Command::kRiskRows:
            return app::run_risk_rows(options);
        case cli::Command::kRiskFit:
            return app::run_risk_fit(options);
        case cli::Command::kRiskScore:
            return app::run_risk_score(options);
        case cli::Command::kNone:
            break;
        }
        return 0;
    } catch (const std::exception& error) {
        print_error_line("mnemo: {}", error.what());
        return 1;
    }
}

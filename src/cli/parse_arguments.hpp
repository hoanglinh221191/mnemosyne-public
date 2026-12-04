#pragma once

#include <filesystem>
#include <span>
#include <string>
#include <string_view>

#include "cli/options.hpp"

namespace mnemo::cli {

// Input conventions shared with TITAN and PROMETHEUS:
//   arg.in        one option per line, -option=value or a bare flag such as -bench-forces;
//                 '#' starts a comment
//   command line  -option value, or a bare flag; a command may also be written without its dash
//   -a <file>     reads that arg.in at that point (allowed in both places)
// Options apply in the order they are read, so a later one wins.

// Applies argv (without the program name) to `options`.
void apply_command_line(std::span<const std::string_view> arguments, Options& options);

// Applies an arg.in file, or arg.in text whose lines `source` names in error messages.
void apply_arg_file(const std::filesystem::path& path, Options& options);
void apply_arg_text(std::string_view text, std::string_view source, Options& options);

// Checks values against each other; throws std::invalid_argument naming the option.
void validate(const Options& options);

// An arg.in that reproduces `options`.
[[nodiscard]] std::string format_arg_file(const Options& options);

[[nodiscard]] std::string usage();

}  // namespace mnemo::cli

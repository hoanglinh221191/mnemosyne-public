#pragma once

#include <span>
#include <string>
#include <string_view>

#include "cli/options.hpp"

namespace mnemo::cli {

// One option. A flag (a command, -help) has an empty value_hint and no format. For a value option,
// apply() throws std::invalid_argument on a bad value and format() prints the current value the way
// arg.in would hold it.
struct OptionSpec {
    std::string_view name;  // lower case, with its leading dash
    std::string_view value_hint;
    std::string_view help;
    void (*apply)(Options& options, std::string_view value);
    std::string (*format)(const Options& options);

    [[nodiscard]] bool takes_value() const noexcept { return !value_hint.empty(); }
};

[[nodiscard]] std::span<const OptionSpec> option_table() noexcept;

// Exact match on a lower-case name with its leading dash; nullptr when there is none.
[[nodiscard]] const OptionSpec* find_option(std::string_view name) noexcept;

// "-info", "-bench-forces"; empty for Command::kNone.
[[nodiscard]] std::string_view command_option_name(Command command) noexcept;

[[nodiscard]] bool is_command_option(std::string_view name) noexcept;

}  // namespace mnemo::cli

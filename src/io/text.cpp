#include "io/text.hpp"

namespace mnemo::io {
namespace {

constexpr std::string_view kArgLine = "[arg.in]";

}  // namespace

Bytes text_payload(const Fields& fields, std::string_view arg_in) {
    std::string text;
    for (const auto& [key, value] : fields) {
        text += key;
        text += '=';
        text += value;
        text += '\n';
    }
    if (!arg_in.empty()) {
        text += kArgLine;
        text += '\n';
        text += arg_in;
    }
    return Bytes(text.begin(), text.end());
}

std::string field_value(std::string_view text, std::string_view key) {
    while (!text.empty()) {
        const std::size_t newline = text.find('\n');
        const std::string_view line = text.substr(0, newline);
        text = newline == std::string_view::npos ? std::string_view{} : text.substr(newline + 1);
        if (line == kArgLine) {
            break;
        }
        if (line.size() > key.size() && line.starts_with(key) && line[key.size()] == '=') {
            return std::string(line.substr(key.size() + 1));
        }
    }
    return {};
}

std::string payload_arg_in(std::string_view text) {
    std::size_t start = 0;
    while (start < text.size()) {
        const std::size_t newline = text.find('\n', start);
        if (text.substr(start, newline == std::string_view::npos ? std::string_view::npos : newline - start) ==
            kArgLine) {
            return newline == std::string_view::npos ? std::string{} : std::string(text.substr(newline + 1));
        }
        if (newline == std::string_view::npos) {
            break;
        }
        start = newline + 1;
    }
    return {};
}

}  // namespace mnemo::io

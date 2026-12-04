#pragma once

#include <cstdio>
#include <format>
#include <string_view>
#include <utility>

namespace mnemo {

// std::format written to a C stream. std::print would do the same, but with libstdc++ its terminal
// path needs the experimental library (-lstdc++exp), which not every cluster toolchain ships.
inline void print_text(std::FILE* stream, std::string_view text) {
    std::fwrite(text.data(), 1, text.size(), stream);
}

template <class... Args>
void print_line(std::format_string<Args...> format, Args&&... args) {
    print_text(stdout, std::format(format, std::forward<Args>(args)...));
    print_text(stdout, "\n");
}

template <class... Args>
void print_error_line(std::format_string<Args...> format, Args&&... args) {
    print_text(stderr, std::format(format, std::forward<Args>(args)...));
    print_text(stderr, "\n");
}

}  // namespace mnemo

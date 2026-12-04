#include "app/risk_paths.hpp"

#include <algorithm>
#include <format>
#include <fstream>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>

namespace mnemo::app {

std::vector<std::filesystem::path> relative_run_paths(const std::vector<std::filesystem::path>& paths) {
    std::vector<std::filesystem::path> absolute;
    std::set<std::filesystem::path> seen;
    for (const std::filesystem::path& path : paths) {
        absolute.push_back(std::filesystem::absolute(path).lexically_normal());
        if (absolute.back().has_filename() == false) {
            absolute.back() = absolute.back().parent_path();
        }
        if (!seen.insert(absolute.back()).second) {
            throw std::invalid_argument(std::format("{} is listed twice", path.string()));
        }
    }
    if (absolute.size() == 1) {
        return {std::filesystem::path{}};
    }
    // The common parent: the longest run of leading components shared by every path, but never a path itself.
    std::vector<std::filesystem::path> common(absolute.front().begin(), absolute.front().end());
    common.pop_back();
    for (const std::filesystem::path& path : absolute) {
        std::vector<std::filesystem::path> parts(path.begin(), path.end());
        parts.pop_back();
        std::size_t k = 0;
        while (k < common.size() && k < parts.size() && common[k] == parts[k]) {
            ++k;
        }
        common.resize(k);
    }
    std::filesystem::path root;
    for (const std::filesystem::path& part : common) {
        root /= part;
    }
    std::vector<std::filesystem::path> out;
    for (const std::filesystem::path& path : absolute) {
        out.push_back(path.lexically_relative(root));
    }
    return out;
}

std::vector<std::filesystem::path> risk_rows_files(const std::filesystem::path& source) {
    std::vector<std::filesystem::path> files;
    if (std::filesystem::is_directory(source)) {
        for (const std::filesystem::directory_entry& entry : std::filesystem::recursive_directory_iterator(source)) {
            if (entry.is_regular_file() && entry.path().filename() == "risk_rows.mnm") {
                files.push_back(entry.path());
            }
        }
        std::sort(files.begin(), files.end());
        if (files.empty()) {
            throw std::runtime_error(std::format("{} holds no risk_rows.mnm", source.string()));
        }
        return files;
    }
    std::ifstream in(source);
    if (!in) {
        throw std::runtime_error(std::format("cannot read {}", source.string()));
    }
    constexpr std::string_view kWhitespace = " \t\r\n\v\f";
    for (std::string line; std::getline(in, line);) {
        std::string_view text = line;
        if (const std::size_t hash = text.find('#'); hash != std::string_view::npos) {
            text = text.substr(0, hash);
        }
        const std::size_t first = text.find_first_not_of(kWhitespace);
        if (first == std::string_view::npos) {
            continue;
        }
        text = text.substr(first, text.find_last_not_of(kWhitespace) - first + 1);
        std::filesystem::path path{std::string(text)};
        if (!path.is_absolute()) {
            path = source.parent_path() / path;
        }
        if (std::filesystem::is_directory(path)) {
            path /= "risk_rows.mnm";
        }
        files.push_back(path);
    }
    if (files.empty()) {
        throw std::runtime_error(std::format("{} lists no rows file", source.string()));
    }
    return files;
}

}  // namespace mnemo::app

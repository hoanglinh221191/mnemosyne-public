#include "validate/report.hpp"

#include <cmath>
#include <format>
#include <fstream>
#include <stdexcept>

namespace mnemo::validate {

void ReportTable::row(std::vector<std::string> cells) {
    if (cells.size() != header_.size()) {
        throw std::invalid_argument("a report row does not have the table's column count");
    }
    rows_.push_back(std::move(cells));
}

std::string ReportTable::markdown() const {
    std::string text = "|";
    std::string rule = "|";
    for (const std::string& name : header_) {
        text += std::format(" {} |", name);
        rule += "---|";
    }
    text += "\n" + rule + "\n";
    for (const std::vector<std::string>& cells : rows_) {
        text += "|";
        for (const std::string& cell : cells) {
            text += std::format(" {} |", cell);
        }
        text += "\n";
    }
    return text;
}

void ReportTable::write_csv(const std::filesystem::path& path) const {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error(std::format("cannot write {}", path.string()));
    }
    const auto quoted = [](const std::string& cell) {
        return cell.find_first_of(",\"") == std::string::npos ? cell : "\"" + cell + "\"";
    };
    for (std::size_t c = 0; c < header_.size(); ++c) {
        out << (c > 0 ? "," : "") << quoted(header_[c]);
    }
    out << '\n';
    for (const std::vector<std::string>& cells : rows_) {
        for (std::size_t c = 0; c < cells.size(); ++c) {
            out << (c > 0 ? "," : "") << quoted(cells[c]);
        }
        out << '\n';
    }
}

std::string number(double value) {
    return std::isfinite(value) ? std::format("{:.6g}", value) : std::string("nan");
}

std::string interval_text(const Interval& interval) {
    return std::format("[{}, {}]", number(interval.low), number(interval.high));
}

}  // namespace mnemo::validate

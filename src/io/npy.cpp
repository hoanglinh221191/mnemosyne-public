#include "io/npy.hpp"

#include <charconv>
#include <cstdint>
#include <cstring>
#include <format>
#include <fstream>
#include <iterator>
#include <stdexcept>

#include "io/bytes.hpp"

namespace mnemo::io {
namespace {

// The value of `key` in the header dict, up to the next ',' outside parentheses (quotes left on).
std::string_view dict_value(std::string_view dict, std::string_view key, const std::string& name) {
    const std::string quoted = std::format("'{}'", key);
    std::size_t at = dict.find(quoted);
    if (at == std::string_view::npos) {
        throw FormatError(std::format("{}: the .npy header has no {}", name, quoted));
    }
    at = dict.find(':', at + quoted.size());
    if (at == std::string_view::npos) {
        throw FormatError(std::format("{}: the .npy header is damaged", name));
    }
    ++at;
    while (at < dict.size() && dict[at] == ' ') {
        ++at;
    }
    std::size_t end = at;
    int depth = 0;
    while (end < dict.size() && (depth > 0 || (dict[end] != ',' && dict[end] != '}'))) {
        depth += dict[end] == '(' ? 1 : dict[end] == ')' ? -1 : 0;
        ++end;
    }
    return dict.substr(at, end - at);
}

}  // namespace

std::string npy_header(std::span<const std::size_t> shape) { return npy_header(shape, "<f8"); }

std::string npy_header(std::span<const std::size_t> shape, std::string_view descr) {
    std::string dims;
    for (std::size_t k = 0; k < shape.size(); ++k) {
        dims += std::format("{}{}", k == 0 ? "" : ", ", shape[k]);
    }
    if (shape.size() == 1) {
        dims += ',';
    }
    std::string dict = std::format("{{'descr': '{}', 'fortran_order': False, 'shape': ({}), }}", descr, dims);
    // Magic (6 bytes), version (2) and header length (2), then the dict padded with spaces and ended by a
    // newline, so that the data start on a multiple of 64 bytes.
    const std::size_t unpadded = 10 + dict.size() + 1;
    dict.append((unpadded + 63) / 64 * 64 - unpadded, ' ');
    dict += '\n';
    std::string header(1, static_cast<char>(0x93));
    header += "NUMPY";
    header += static_cast<char>(1);
    header += static_cast<char>(0);
    const auto length = static_cast<std::uint16_t>(dict.size());
    header += static_cast<char>(length & 0xFFU);
    header += static_cast<char>(length >> 8U);
    return header + dict;
}

void write_npy(const std::filesystem::path& path, std::string_view descr, std::size_t count, const void* data,
               std::size_t bytes) {
    std::ofstream out(path, std::ios::binary);
    if (!out) {
        throw std::runtime_error(std::format("cannot write {}", path.string()));
    }
    const std::size_t shape[1] = {count};
    const std::string header = npy_header(shape, descr);
    out.write(header.data(), static_cast<std::streamsize>(header.size()));
    if (bytes > 0) {
        out.write(static_cast<const char*>(data), static_cast<std::streamsize>(bytes));
    }
    if (!out) {
        throw std::runtime_error(std::format("cannot write {}", path.string()));
    }
}

NpyIntegers read_npy_integers(const std::filesystem::path& path) {
    const std::string name = path.string();
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        throw std::runtime_error(std::format("cannot read {}", name));
    }
    const std::string bytes{std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
    if (bytes.size() < 10 || static_cast<unsigned char>(bytes[0]) != 0x93 || bytes.compare(1, 5, "NUMPY") != 0) {
        throw FormatError(std::format("{}: not a .npy file", name));
    }
    const auto major = static_cast<unsigned char>(bytes[6]);
    std::size_t header_length = 0;
    std::size_t prefix = 0;
    if (major == 1) {
        header_length = static_cast<unsigned char>(bytes[8]) | static_cast<std::size_t>(static_cast<unsigned char>(bytes[9])) << 8U;
        prefix = 10;
    } else if (major == 2 || major == 3) {
        if (bytes.size() < 12) {
            throw FormatError(std::format("{}: truncated .npy header", name));
        }
        for (std::size_t k = 0; k < 4; ++k) {
            header_length |= static_cast<std::size_t>(static_cast<unsigned char>(bytes[8 + k])) << (8U * k);
        }
        prefix = 12;
    } else {
        throw FormatError(std::format("{}: .npy format version {} is not read", name, major));
    }
    if (bytes.size() < prefix + header_length) {
        throw FormatError(std::format("{}: truncated .npy header", name));
    }
    const std::string_view dict(bytes.data() + prefix, header_length);
    const std::string_view descr = dict_value(dict, "descr", name);
    std::size_t width = 0;
    if (descr == "'<i8'") {
        width = 8;
    } else if (descr == "'<i4'") {
        width = 4;
    } else if (descr == "'<i2'") {
        width = 2;
    } else if (descr == "'|i1'") {
        width = 1;
    } else {
        throw FormatError(std::format("{}: type {} is not a signed integer type this reader takes", name, descr));
    }
    if (dict_value(dict, "fortran_order", name) != "False") {
        throw FormatError(std::format("{}: Fortran order is not read", name));
    }
    std::string_view shape_text = dict_value(dict, "shape", name);
    if (shape_text.size() < 2 || shape_text.front() != '(' || shape_text.back() != ')') {
        throw FormatError(std::format("{}: shape {} is not a tuple", name, shape_text));
    }
    shape_text = shape_text.substr(1, shape_text.size() - 2);
    NpyIntegers out;
    std::size_t count = 1;
    while (!shape_text.empty()) {
        const std::size_t first = shape_text.find_first_not_of(" ,");
        if (first == std::string_view::npos) {
            break;
        }
        shape_text.remove_prefix(first);
        std::size_t dim = 0;
        const auto [end, error] = std::from_chars(shape_text.data(), shape_text.data() + shape_text.size(), dim);
        if (error != std::errc{}) {
            throw FormatError(std::format("{}: shape {} is damaged", name, dict_value(dict, "shape", name)));
        }
        out.shape.push_back(dim);
        count *= dim;
        shape_text.remove_prefix(static_cast<std::size_t>(end - shape_text.data()));
    }
    const std::size_t data = prefix + header_length;
    if (bytes.size() - data != count * width) {
        throw FormatError(std::format("{}: {} bytes of data for {} values of {} bytes", name, bytes.size() - data,
                                      count, width));
    }
    out.values.resize(count);
    for (std::size_t i = 0; i < count; ++i) {
        const char* p = bytes.data() + data + i * width;
        if (width == 8) {
            std::int64_t v = 0;
            std::memcpy(&v, p, 8);
            out.values[i] = v;
        } else if (width == 4) {
            std::int32_t v = 0;
            std::memcpy(&v, p, 4);
            out.values[i] = v;
        } else if (width == 2) {
            std::int16_t v = 0;
            std::memcpy(&v, p, 2);
            out.values[i] = v;
        } else {
            out.values[i] = static_cast<std::int8_t>(*p);
        }
    }
    return out;
}

}  // namespace mnemo::io

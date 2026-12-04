#pragma once

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace mnemo::io {

// The header of a NumPy .npy file, format 1.0, for a C-ordered array of little-endian doubles of the given
// shape; the raw values follow it.
[[nodiscard]] std::string npy_header(std::span<const std::size_t> shape);

// The same for any NumPy type string: '<f8' (double), '|i1', '<i2', '<i4', '<i8' (signed integers), '|b1' (bool,
// one byte of 0 or 1), '<u4' and so on.
[[nodiscard]] std::string npy_header(std::span<const std::size_t> shape, std::string_view descr);

// A one-dimensional .npy file of `count` values of type descr, `bytes` bytes of little-endian data.
void write_npy(const std::filesystem::path& path, std::string_view descr, std::size_t count, const void* data,
               std::size_t bytes);

// A C-ordered array of signed integers read from a .npy file (format 1.0, 2.0 or 3.0; type '<i8', '<i4', '<i2' or
// '|i1'), widened to 64 bits. Throws io::FormatError for another type, Fortran order or a truncated file.
struct NpyIntegers {
    std::vector<std::size_t> shape;
    std::vector<std::int64_t> values;
};
[[nodiscard]] NpyIntegers read_npy_integers(const std::filesystem::path& path);

}  // namespace mnemo::io

#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <span>
#include <string>
#include <string_view>

namespace mnemo::io {

// SHA-256 (FIPS 180-4), streamed: update() any number of times, then digest() once.
class Sha256 {
public:
    Sha256() noexcept;
    void update(std::span<const std::byte> data) noexcept;
    void update(std::string_view text) noexcept;
    [[nodiscard]] std::array<std::uint8_t, 32> digest() noexcept;

private:
    void block(const std::uint8_t* data) noexcept;

    std::array<std::uint32_t, 8> state_;
    std::array<std::uint8_t, 64> buffer_{};
    std::size_t buffered_ = 0;
    std::uint64_t length_ = 0;  // bytes
};

[[nodiscard]] std::string to_hex(std::span<const std::uint8_t> bytes);
[[nodiscard]] std::string sha256_hex(std::string_view text);
// The digest of a file's bytes, in lower-case hex. Throws std::runtime_error when the file cannot be read.
[[nodiscard]] std::string sha256_file(const std::filesystem::path& path);

// FILE.sha256 next to FILE, in the format of sha256sum: "<hex>  <file name>\n".
void write_sha256_file(const std::filesystem::path& path);
// Checks FILE against FILE.sha256, or failing that the file with FILE's extension replaced by .sha256 (as
// coef_P1.sha256 for coef_P1.json); only the first field is read, so "<hex>  name" and "<hex> *name" both work.
// Returns the .sha256 file used. Throws std::runtime_error when there is none or the digests differ.
std::filesystem::path check_sha256_file(const std::filesystem::path& path);

}  // namespace mnemo::io

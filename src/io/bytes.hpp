#pragma once

#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace mnemo::io {

static_assert(std::endian::native == std::endian::little, "MNEMOSYNE files are little-endian, and so must the host be");

using Bytes = std::vector<std::uint8_t>;

// A file or a payload that does not hold what its format says.
struct FormatError : std::runtime_error {
    using std::runtime_error::runtime_error;
};

// Appends trivially copyable values to a byte buffer in the host's (little-endian) byte order.
class ByteWriter {
public:
    explicit ByteWriter(Bytes& out) noexcept : out_(out) {}

    template <class T>
    void put(const T& value) {
        static_assert(std::is_trivially_copyable_v<T>);
        const auto* first = reinterpret_cast<const std::uint8_t*>(&value);
        out_.insert(out_.end(), first, first + sizeof(T));
    }

    template <class T>
    void put_array(std::span<const T> values) {
        static_assert(std::is_trivially_copyable_v<T>);
        const auto* first = reinterpret_cast<const std::uint8_t*>(values.data());
        out_.insert(out_.end(), first, first + values.size_bytes());
    }

    [[nodiscard]] Bytes& buffer() noexcept { return out_; }

private:
    Bytes& out_;
};

// Reads values back in the order they were put; running past the end is a FormatError.
class ByteReader {
public:
    explicit ByteReader(std::span<const std::uint8_t> in) noexcept : in_(in) {}

    template <class T>
    [[nodiscard]] T get() {
        static_assert(std::is_trivially_copyable_v<T>);
        T value;
        std::memcpy(&value, take(sizeof(T)).data(), sizeof(T));
        return value;
    }

    template <class T>
    void get_array(std::span<T> values) {
        static_assert(std::is_trivially_copyable_v<T>);
        const std::span<const std::uint8_t> bytes = take(values.size_bytes());
        if (!bytes.empty()) {
            std::memcpy(values.data(), bytes.data(), bytes.size());
        }
    }

    [[nodiscard]] std::span<const std::uint8_t> take(std::size_t count) {
        if (in_.size() - position_ < count) {
            throw FormatError("a record payload ends before its contents do");
        }
        const std::span<const std::uint8_t> bytes = in_.subspan(position_, count);
        position_ += count;
        return bytes;
    }

    [[nodiscard]] std::size_t remaining() const noexcept { return in_.size() - position_; }

private:
    std::span<const std::uint8_t> in_;
    std::size_t position_ = 0;
};

// Narrows an integer, refusing to lose its value.
template <class To, class From>
[[nodiscard]] To checked_cast(From value, const char* what) {
    if (!std::in_range<To>(value)) {
        throw FormatError(std::string(what) + " does not fit the file format");
    }
    return static_cast<To>(value);
}

}  // namespace mnemo::io

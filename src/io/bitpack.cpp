#include "io/bitpack.hpp"

#include <algorithm>
#include <bit>
#include <format>

namespace mnemo::io {

void pack(std::span<const std::uint32_t> values, Bytes& out) {
    for (std::size_t begin = 0; begin < values.size(); begin += kPackBlock) {
        const std::size_t end = std::min(values.size(), begin + kPackBlock);
        std::uint32_t any = 0;
        for (std::size_t k = begin; k < end; ++k) {
            any |= values[k];
        }
        const auto width = static_cast<unsigned>(std::bit_width(any));
        out.push_back(static_cast<std::uint8_t>(width));
        std::uint64_t accumulator = 0;
        unsigned bits = 0;
        for (std::size_t k = begin; k < end; ++k) {
            accumulator |= static_cast<std::uint64_t>(values[k]) << bits;
            bits += width;
            while (bits >= 8) {
                out.push_back(static_cast<std::uint8_t>(accumulator));
                accumulator >>= 8U;
                bits -= 8;
            }
        }
        if (bits > 0) {
            out.push_back(static_cast<std::uint8_t>(accumulator));
        }
    }
}

void unpack(ByteReader& in, std::span<std::uint32_t> values) {
    for (std::size_t begin = 0; begin < values.size(); begin += kPackBlock) {
        const std::size_t count = std::min(values.size() - begin, kPackBlock);
        const unsigned width = in.get<std::uint8_t>();
        if (width > 32) {
            throw FormatError(std::format("a packed block claims {} bits per value", width));
        }
        const std::span<const std::uint8_t> bytes = in.take((count * width + 7) / 8);
        const std::uint64_t mask = width == 32 ? 0xFFFFFFFFULL : (1ULL << width) - 1ULL;
        std::uint64_t accumulator = 0;
        unsigned bits = 0;
        std::size_t next = 0;
        for (std::size_t k = 0; k < count; ++k) {
            while (bits < width) {
                accumulator |= static_cast<std::uint64_t>(bytes[next++]) << bits;
                bits += 8;
            }
            values[begin + k] = static_cast<std::uint32_t>(accumulator & mask);
            accumulator >>= width;
            bits -= width;
        }
    }
}

}  // namespace mnemo::io

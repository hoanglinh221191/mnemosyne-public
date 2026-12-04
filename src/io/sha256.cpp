#include "io/sha256.hpp"

#include <bit>
#include <format>
#include <fstream>
#include <stdexcept>
#include <vector>

namespace mnemo::io {
namespace {

constexpr std::array<std::uint32_t, 64> kRound = {
    0x428a2f98U, 0x71374491U, 0xb5c0fbcfU, 0xe9b5dba5U, 0x3956c25bU, 0x59f111f1U, 0x923f82a4U, 0xab1c5ed5U,
    0xd807aa98U, 0x12835b01U, 0x243185beU, 0x550c7dc3U, 0x72be5d74U, 0x80deb1feU, 0x9bdc06a7U, 0xc19bf174U,
    0xe49b69c1U, 0xefbe4786U, 0x0fc19dc6U, 0x240ca1ccU, 0x2de92c6fU, 0x4a7484aaU, 0x5cb0a9dcU, 0x76f988daU,
    0x983e5152U, 0xa831c66dU, 0xb00327c8U, 0xbf597fc7U, 0xc6e00bf3U, 0xd5a79147U, 0x06ca6351U, 0x14292967U,
    0x27b70a85U, 0x2e1b2138U, 0x4d2c6dfcU, 0x53380d13U, 0x650a7354U, 0x766a0abbU, 0x81c2c92eU, 0x92722c85U,
    0xa2bfe8a1U, 0xa81a664bU, 0xc24b8b70U, 0xc76c51a3U, 0xd192e819U, 0xd6990624U, 0xf40e3585U, 0x106aa070U,
    0x19a4c116U, 0x1e376c08U, 0x2748774cU, 0x34b0bcb5U, 0x391c0cb3U, 0x4ed8aa4aU, 0x5b9cca4fU, 0x682e6ff3U,
    0x748f82eeU, 0x78a5636fU, 0x84c87814U, 0x8cc70208U, 0x90befffaU, 0xa4506cebU, 0xbef9a3f7U, 0xc67178f2U};

}  // namespace

Sha256::Sha256() noexcept
    : state_{0x6a09e667U, 0xbb67ae85U, 0x3c6ef372U, 0xa54ff53aU, 0x510e527fU, 0x9b05688cU, 0x1f83d9abU, 0x5be0cd19U} {}

void Sha256::block(const std::uint8_t* data) noexcept {
    std::array<std::uint32_t, 64> w{};
    for (std::size_t t = 0; t < 16; ++t) {
        w[t] = (static_cast<std::uint32_t>(data[4 * t]) << 24U) | (static_cast<std::uint32_t>(data[4 * t + 1]) << 16U) |
               (static_cast<std::uint32_t>(data[4 * t + 2]) << 8U) | static_cast<std::uint32_t>(data[4 * t + 3]);
    }
    for (std::size_t t = 16; t < 64; ++t) {
        const std::uint32_t s0 = std::rotr(w[t - 15], 7) ^ std::rotr(w[t - 15], 18) ^ (w[t - 15] >> 3U);
        const std::uint32_t s1 = std::rotr(w[t - 2], 17) ^ std::rotr(w[t - 2], 19) ^ (w[t - 2] >> 10U);
        w[t] = w[t - 16] + s0 + w[t - 7] + s1;
    }
    std::uint32_t a = state_[0];
    std::uint32_t b = state_[1];
    std::uint32_t c = state_[2];
    std::uint32_t d = state_[3];
    std::uint32_t e = state_[4];
    std::uint32_t f = state_[5];
    std::uint32_t g = state_[6];
    std::uint32_t h = state_[7];
    for (std::size_t t = 0; t < 64; ++t) {
        const std::uint32_t big1 = std::rotr(e, 6) ^ std::rotr(e, 11) ^ std::rotr(e, 25);
        const std::uint32_t choose = (e & f) ^ (~e & g);
        const std::uint32_t t1 = h + big1 + choose + kRound[t] + w[t];
        const std::uint32_t big0 = std::rotr(a, 2) ^ std::rotr(a, 13) ^ std::rotr(a, 22);
        const std::uint32_t majority = (a & b) ^ (a & c) ^ (b & c);
        const std::uint32_t t2 = big0 + majority;
        h = g;
        g = f;
        f = e;
        e = d + t1;
        d = c;
        c = b;
        b = a;
        a = t1 + t2;
    }
    state_[0] += a;
    state_[1] += b;
    state_[2] += c;
    state_[3] += d;
    state_[4] += e;
    state_[5] += f;
    state_[6] += g;
    state_[7] += h;
}

void Sha256::update(std::span<const std::byte> data) noexcept {
    length_ += data.size();
    std::size_t k = 0;
    while (k < data.size()) {
        if (buffered_ == 0 && data.size() - k >= 64) {
            block(reinterpret_cast<const std::uint8_t*>(data.data() + k));
            k += 64;
            continue;
        }
        buffer_[buffered_++] = static_cast<std::uint8_t>(data[k++]);
        if (buffered_ == 64) {
            block(buffer_.data());
            buffered_ = 0;
        }
    }
}

void Sha256::update(std::string_view text) noexcept { update(std::as_bytes(std::span<const char>(text))); }

std::array<std::uint8_t, 32> Sha256::digest() noexcept {
    const std::uint64_t bits = length_ * 8U;
    std::array<std::byte, 72> pad{};
    pad[0] = std::byte{0x80};
    const std::size_t zeros = (buffered_ < 56 ? 56 - buffered_ : 120 - buffered_);
    for (std::size_t i = 0; i < 8; ++i) {
        pad[zeros + i] = static_cast<std::byte>(bits >> (56U - 8U * i));
    }
    const std::uint64_t length = length_;
    update(std::span<const std::byte>(pad.data(), zeros + 8));
    length_ = length;
    std::array<std::uint8_t, 32> out{};
    for (std::size_t i = 0; i < 8; ++i) {
        out[4 * i] = static_cast<std::uint8_t>(state_[i] >> 24U);
        out[4 * i + 1] = static_cast<std::uint8_t>(state_[i] >> 16U);
        out[4 * i + 2] = static_cast<std::uint8_t>(state_[i] >> 8U);
        out[4 * i + 3] = static_cast<std::uint8_t>(state_[i]);
    }
    return out;
}

std::string to_hex(std::span<const std::uint8_t> bytes) {
    std::string out;
    out.reserve(bytes.size() * 2);
    for (const std::uint8_t b : bytes) {
        out += std::format("{:02x}", b);
    }
    return out;
}

std::string sha256_hex(std::string_view text) {
    Sha256 hash;
    hash.update(text);
    return to_hex(hash.digest());
}

std::string sha256_file(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        throw std::runtime_error(std::format("cannot read {}", path.string()));
    }
    Sha256 hash;
    std::vector<char> chunk(1U << 20U);
    while (in) {
        in.read(chunk.data(), static_cast<std::streamsize>(chunk.size()));
        const auto got = static_cast<std::size_t>(in.gcount());
        hash.update(std::as_bytes(std::span<const char>(chunk.data(), got)));
    }
    if (in.bad()) {
        throw std::runtime_error(std::format("cannot read {}", path.string()));
    }
    return to_hex(hash.digest());
}

void write_sha256_file(const std::filesystem::path& path) {
    const std::string hex = sha256_file(path);
    std::filesystem::path out = path;
    out += ".sha256";
    std::ofstream file(out, std::ios::binary);
    file << hex << "  " << path.filename().string() << "\n";
    if (!file) {
        throw std::runtime_error(std::format("cannot write {}", out.string()));
    }
}

std::filesystem::path check_sha256_file(const std::filesystem::path& path) {
    std::filesystem::path record = path;
    record += ".sha256";
    if (!std::filesystem::exists(record)) {
        std::filesystem::path other = path;
        other.replace_extension(".sha256");
        if (std::filesystem::exists(other)) {
            record = other;
        }
    }
    std::ifstream in(record);
    std::string expected;
    if (!(in >> expected)) {
        throw std::runtime_error(
            std::format("{} is missing or empty: the file is not locked", record.string()));
    }
    const std::string actual = sha256_file(path);
    if (actual != expected) {
        throw std::runtime_error(
            std::format("{} has sha256 {}, but {} records {}", path.string(), actual, record.string(), expected));
    }
    return record;
}

}  // namespace mnemo::io

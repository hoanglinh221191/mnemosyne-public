#include "io/record.hpp"

#include <array>
#include <cstring>
#include <format>
#include <stdexcept>
#include <utility>

#include "io/crc32c.hpp"

namespace mnemo::io {
namespace {

constexpr std::array<char, 4> kMagic{'M', 'N', 'M', 'O'};

using Header = std::array<std::uint8_t, kRecordHeaderBytes>;

Header make_header(RecordKind kind, std::uint64_t step, std::span<const std::uint8_t> payload) {
    Header header{};
    const auto kind_value = static_cast<std::uint16_t>(kind);
    const std::uint16_t codec = 0;
    const std::uint64_t size = payload.size();
    const std::uint32_t payload_crc = crc32c(payload);
    std::memcpy(header.data(), kMagic.data(), 4);
    std::memcpy(header.data() + 4, &kind_value, 2);
    std::memcpy(header.data() + 6, &codec, 2);
    std::memcpy(header.data() + 8, &step, 8);
    std::memcpy(header.data() + 16, &size, 8);
    std::memcpy(header.data() + 24, &payload_crc, 4);
    const std::uint32_t header_crc = crc32c(std::span<const std::uint8_t>(header.data(), 28));
    std::memcpy(header.data() + 28, &header_crc, 4);
    return header;
}

struct ParsedHeader {
    RecordKind kind{};
    std::uint64_t step = 0;
    std::uint64_t size = 0;
    std::uint32_t payload_crc = 0;
};

// The header's fields, or nullopt and the reason it is not a valid header.
std::optional<ParsedHeader> parse_header(const Header& header, std::string& reason) {
    if (std::memcmp(header.data(), kMagic.data(), 4) != 0) {
        reason = "no record starts here";
        return std::nullopt;
    }
    std::uint32_t stored_crc = 0;
    std::memcpy(&stored_crc, header.data() + 28, 4);
    if (crc32c(std::span<const std::uint8_t>(header.data(), 28)) != stored_crc) {
        reason = "the record header fails its CRC";
        return std::nullopt;
    }
    std::uint16_t kind = 0;
    std::uint16_t codec = 0;
    ParsedHeader parsed;
    std::memcpy(&kind, header.data() + 4, 2);
    std::memcpy(&codec, header.data() + 6, 2);
    std::memcpy(&parsed.step, header.data() + 8, 8);
    std::memcpy(&parsed.size, header.data() + 16, 8);
    std::memcpy(&parsed.payload_crc, header.data() + 24, 4);
    if (codec != 0) {
        reason = std::format("the record uses payload codec {}, which this version cannot read", codec);
        return std::nullopt;
    }
    parsed.kind = static_cast<RecordKind>(kind);
    return parsed;
}

}  // namespace

std::string_view record_kind_name(RecordKind kind) noexcept {
    switch (kind) {
    case RecordKind::kFile:
        return "FILE";
    case RecordKind::kTopology:
        return "TOPOLOGY";
    case RecordKind::kSegment:
        return "SEGMENT";
    case RecordKind::kFrame:
        return "FRAME";
    case RecordKind::kGraph:
        return "GRAPH";
    case RecordKind::kEvents:
        return "EVENTS";
    case RecordKind::kEnergy:
        return "ENERGY";
    case RecordKind::kState:
        return "STATE";
    case RecordKind::kLists:
        return "LISTS";
    case RecordKind::kStickers:
        return "STICKERS";
    case RecordKind::kTotals:
        return "TOTALS";
    case RecordKind::kStreams:
        return "STREAMS";
    case RecordKind::kEnd:
        return "END";
    case RecordKind::kImpulses:
        return "IMPULSES";
    case RecordKind::kRiskRows:
        return "RISK_ROWS";
    }
    return "unknown";
}

RecordWriter::RecordWriter(std::filesystem::path path, std::ofstream out, const StreamMark& mark)
    : path_(std::move(path)), out_(std::move(out)), mark_(mark) {}

RecordWriter RecordWriter::create(const std::filesystem::path& path) {
    std::ofstream out(path, std::ios::binary | std::ios::trunc);
    if (!out) {
        throw std::runtime_error(std::format("cannot create {}", path.string()));
    }
    return RecordWriter(path, std::move(out), StreamMark{});
}

void check_mark(const std::filesystem::path& path, const StreamMark& mark) {
    if (!std::filesystem::exists(path)) {
        throw FormatError(std::format("{} is missing, but the checkpoint recorded {} bytes of it", path.string(),
                                      mark.bytes));
    }
    const std::uint64_t size = std::filesystem::file_size(path);
    if (size < mark.bytes) {
        throw FormatError(std::format("{} holds {} bytes, fewer than the {} its checkpoint recorded", path.string(),
                                      size, mark.bytes));
    }
    if (mark.records > 0) {
        const std::optional<Record> last = read_record_at(path, mark.last_offset);
        if (!last || last->offset + kRecordHeaderBytes + last->payload_size != mark.bytes ||
            last->step != mark.last_step) {
            throw FormatError(std::format("{}: the record the checkpoint recorded at byte {} is damaged or moved",
                                          path.string(), mark.last_offset));
        }
    }
}

RecordWriter RecordWriter::resume(const std::filesystem::path& path, const StreamMark& mark) {
    check_mark(path, mark);
    if (std::filesystem::file_size(path) > mark.bytes) {
        std::filesystem::resize_file(path, mark.bytes);
    }
    std::ofstream out(path, std::ios::binary | std::ios::app);
    if (!out) {
        throw std::runtime_error(std::format("cannot reopen {}", path.string()));
    }
    return RecordWriter(path, std::move(out), mark);
}

void RecordWriter::write(RecordKind kind, std::uint64_t step, std::span<const std::uint8_t> payload) {
    const Header header = make_header(kind, step, payload);
    out_.write(reinterpret_cast<const char*>(header.data()), static_cast<std::streamsize>(header.size()));
    out_.write(reinterpret_cast<const char*>(payload.data()), static_cast<std::streamsize>(payload.size()));
    if (!out_) {
        throw std::runtime_error(std::format("cannot write {}", path_.string()));
    }
    mark_.last_offset = mark_.bytes;
    mark_.bytes += kRecordHeaderBytes + payload.size();
    mark_.records += 1;
    mark_.last_step = step;
}

void RecordWriter::flush() {
    out_.flush();
    if (!out_) {
        throw std::runtime_error(std::format("cannot write {}", path_.string()));
    }
}

RecordReader::RecordReader(const std::filesystem::path& path) : path_(path), in_(path, std::ios::binary) {
    if (!in_) {
        throw std::runtime_error(std::format("cannot open {}", path.string()));
    }
    size_ = std::filesystem::file_size(path);
}

std::optional<Record> RecordReader::next(bool skip_payload) {
    if (!reason_.empty() || position_ >= size_) {
        return std::nullopt;
    }
    const auto stop = [this](std::string why) {
        reason_ = std::format("byte {} of {}: {}", position_, path_.filename().string(), why);
        return std::nullopt;
    };
    if (size_ - position_ < kRecordHeaderBytes) {
        return stop(std::format("{} bytes left, too few for a record header (a cut tail)", size_ - position_));
    }
    Header header{};
    in_.seekg(static_cast<std::streamoff>(position_));
    in_.read(reinterpret_cast<char*>(header.data()), static_cast<std::streamsize>(header.size()));
    if (!in_) {
        return stop("cannot read the record header");
    }
    std::string why;
    const std::optional<ParsedHeader> parsed = parse_header(header, why);
    if (!parsed) {
        return stop(why);
    }
    if (parsed->size > size_ - position_ - kRecordHeaderBytes) {
        return stop("the record runs past the end of the file (a cut tail)");
    }
    Record record{parsed->kind, parsed->step, position_, parsed->size, {}};
    if (!skip_payload) {
        record.payload.resize(static_cast<std::size_t>(parsed->size));
        in_.read(reinterpret_cast<char*>(record.payload.data()), static_cast<std::streamsize>(parsed->size));
        if (!in_) {
            return stop("cannot read the record payload");
        }
        if (crc32c(record.payload) != parsed->payload_crc) {
            return stop(std::format("the {} record fails its payload CRC", record_kind_name(parsed->kind)));
        }
    }
    position_ += kRecordHeaderBytes + parsed->size;
    return record;
}

std::optional<Record> read_record_at(const std::filesystem::path& path, std::uint64_t offset) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        return std::nullopt;
    }
    const std::uint64_t size = std::filesystem::file_size(path);
    if (offset > size || size - offset < kRecordHeaderBytes) {
        return std::nullopt;
    }
    Header header{};
    in.seekg(static_cast<std::streamoff>(offset));
    in.read(reinterpret_cast<char*>(header.data()), static_cast<std::streamsize>(header.size()));
    std::string why;
    const std::optional<ParsedHeader> parsed = parse_header(header, why);
    if (!in || !parsed || parsed->size > size - offset - kRecordHeaderBytes) {
        return std::nullopt;
    }
    Record record{parsed->kind, parsed->step, offset, parsed->size, Bytes(static_cast<std::size_t>(parsed->size))};
    in.read(reinterpret_cast<char*>(record.payload.data()), static_cast<std::streamsize>(parsed->size));
    if (!in || crc32c(record.payload) != parsed->payload_crc) {
        return std::nullopt;
    }
    return record;
}

}  // namespace mnemo::io

#pragma once

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <optional>
#include <span>
#include <string>
#include <string_view>

#include "io/bytes.hpp"

namespace mnemo::io {

// Every MNEMOSYNE output file is a sequence of records, each a 32-byte header and its payload, no padding:
//    0  char[4] "MNMO"      4  u16 kind      6  u16 codec (0: none; others reserved)      8  u64 step
//   16  u64 payload size   24  u32 CRC-32C of the payload                                 28  u32 CRC-32C of bytes 0-27
enum class RecordKind : std::uint16_t {
    kFile = 1,
    kTopology = 2,
    kSegment = 3,
    kFrame = 4,
    kGraph = 5,
    kEvents = 6,
    kEnergy = 7,
    kState = 8,
    kLists = 9,
    kStickers = 10,
    kTotals = 11,
    kStreams = 12,
    kEnd = 13,
    kImpulses = 14,
    kRiskRows = 15,  // the rows of one frame in risk_rows.mnm (analysis/risk/rows_file.hpp)
};

inline constexpr std::size_t kRecordHeaderBytes = 32;

[[nodiscard]] std::string_view record_kind_name(RecordKind kind) noexcept;

struct Record {
    RecordKind kind{};
    std::uint64_t step = 0;
    std::uint64_t offset = 0;  // of the header in the file
    std::uint64_t payload_size = 0;
    Bytes payload;  // empty when the reader skipped it
};

// Where a stream stood: what a checkpoint records, and what a continued run cuts the file back to.
struct StreamMark {
    std::uint64_t bytes = 0;
    std::uint64_t records = 0;
    std::uint64_t last_step = 0;
    std::uint64_t last_offset = 0;  // header of the last record
};

// Appends records to one file.
class RecordWriter {
public:
    // Creates the file, or empties an existing one.
    [[nodiscard]] static RecordWriter create(const std::filesystem::path& path);
    // Reopens a file at a checkpoint's mark: checks that the record ending at mark.bytes is intact, cuts what
    // follows and appends from there. Throws FormatError when the file is shorter or that record is damaged.
    [[nodiscard]] static RecordWriter resume(const std::filesystem::path& path, const StreamMark& mark);

    void write(RecordKind kind, std::uint64_t step, std::span<const std::uint8_t> payload);
    // Hands everything written so far to the operating system (the standard library has no fsync).
    void flush();

    [[nodiscard]] const StreamMark& mark() const noexcept { return mark_; }
    [[nodiscard]] const std::filesystem::path& path() const noexcept { return path_; }

private:
    RecordWriter(std::filesystem::path path, std::ofstream out, const StreamMark& mark);

    std::filesystem::path path_;
    std::ofstream out_;
    StreamMark mark_;
};

// Reads the records of one file from its start. It stops at the first record whose magic, header CRC,
// size or payload CRC fails: what follows is a cut tail or damage, and stop_reason() says which.
class RecordReader {
public:
    explicit RecordReader(const std::filesystem::path& path);

    // The next intact record; with skip_payload its payload is neither read nor checked (quick scans).
    [[nodiscard]] std::optional<Record> next(bool skip_payload = false);

    [[nodiscard]] std::uint64_t valid_bytes() const noexcept { return position_; }
    [[nodiscard]] std::uint64_t file_bytes() const noexcept { return size_; }
    // Empty after a clean end of file.
    [[nodiscard]] const std::string& stop_reason() const noexcept { return reason_; }

private:
    std::filesystem::path path_;
    std::ifstream in_;
    std::uint64_t size_ = 0;
    std::uint64_t position_ = 0;
    std::string reason_;
};

// The record whose header starts at `offset`, with both CRCs checked; nullopt when it is not intact.
[[nodiscard]] std::optional<Record> read_record_at(const std::filesystem::path& path, std::uint64_t offset);

// Checks, without changing the file, that it reaches a checkpoint's mark and that the record ending there
// is intact; throws FormatError otherwise.
void check_mark(const std::filesystem::path& path, const StreamMark& mark);

}  // namespace mnemo::io

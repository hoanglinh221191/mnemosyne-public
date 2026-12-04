#include "analysis/risk/rows_file.hpp"

#include <charconv>
#include <format>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <utility>

#include "io/bitpack.hpp"
#include "io/bytes.hpp"
#include "io/npy.hpp"
#include "io/record.hpp"
#include "io/text.hpp"

namespace mnemo::analysis::risk {
namespace {

constexpr std::string_view kRole = "risk_rows";
constexpr std::string_view kRowsVersion = "1";

std::string join(const std::vector<double>& values) {
    std::string out;
    for (std::size_t k = 0; k < values.size(); ++k) {
        out += std::format("{}{}", k == 0 ? "" : ",", values[k]);
    }
    return out;
}

template <class T>
T parse_field(std::string_view text, std::string_view key, const std::filesystem::path& path) {
    const std::string value = io::field_value(text, key);
    T out{};
    const char* first = value.data();
    const char* last = first + value.size();
    const std::from_chars_result result = std::from_chars(first, last, out);
    if (value.empty() || result.ec != std::errc{} || result.ptr != last) {
        throw io::FormatError(std::format("{}: field {} = '{}' is not a number", path.string(), key, value));
    }
    return out;
}

std::vector<double> parse_list(std::string_view text, std::string_view key, const std::filesystem::path& path) {
    const std::string value = io::field_value(text, key);
    std::vector<double> out;
    std::size_t start = 0;
    while (start <= value.size() && !value.empty()) {
        const std::size_t comma = std::min(value.find(',', start), value.size());
        double number = 0.0;
        const char* first = value.data() + start;
        const char* last = value.data() + comma;
        const std::from_chars_result result = std::from_chars(first, last, number);
        if (first == last || result.ec != std::errc{} || result.ptr != last) {
            throw io::FormatError(std::format("{}: field {} = '{}' is not a list of numbers", path.string(), key, value));
        }
        out.push_back(number);
        start = comma + 1;
    }
    return out;
}

void put_column(const std::vector<std::uint32_t>& values, io::Bytes& out) { io::pack(values, out); }

}  // namespace

RowsHeader header_of(const RunRows& rows) {
    RowsHeader h;
    h.run = rows.run.generic_string();
    h.ages = rows.params.windows.ages;
    h.half = rows.params.windows.half;
    h.horizon = rows.params.windows.horizon;
    h.weights = rows.params.weights;
    h.origin_step = rows.plan.origin_step;
    h.horizon_steps = rows.plan.horizon_steps;
    h.dt = rows.dt;
    h.chains = rows.chains;
    h.motifs = rows.motifs;
    h.beads = rows.beads;
    h.frames = rows.frames.size();
    h.rows = rows.checks.rows;
    h.checks = rows.checks;
    return h;
}

void write_rows_file(const std::filesystem::path& path, const RunRows& rows) {
    const RowsHeader h = header_of(rows);
    const RowChecks& c = h.checks;
    const io::Fields fields{
        {"format", std::string(io::kFormatName)},
        {"version", std::string(io::kFormatVersion)},
        {"role", std::string(kRole)},
        {"rows_version", std::string(kRowsVersion)},
        {"run", h.run},
        {"ages", join(h.ages)},
        {"half", std::format("{}", h.half)},
        {"horizon", std::format("{}", h.horizon)},
        {"weights", join(h.weights)},
        {"origin_step", std::format("{}", h.origin_step)},
        {"horizon_steps", std::format("{}", h.horizon_steps)},
        {"dt", std::format("{}", h.dt)},
        {"chains", std::format("{}", h.chains)},
        {"motifs", std::format("{}", h.motifs)},
        {"beads", std::format("{}", h.beads)},
        {"frames", std::format("{}", h.frames)},
        {"rows", std::format("{}", h.rows)},
        {"events", std::format("{}", c.events)},
        {"mismatched_frames", std::format("{}", c.mismatched_frames)},
        {"reference_rows", std::format("{}", c.reference_rows)},
        {"reference_worst", std::format("{}", c.reference_worst)},
        {"tree_rows", std::format("{}", c.tree_rows)},
        {"tree_worst", std::format("{}", c.tree_worst)},
        {"rayleigh_worst", std::format("{}", c.rayleigh_worst)},
        {"largest_component", std::format("{}", c.largest_component)},
    };
    io::RecordWriter writer = io::RecordWriter::create(path);
    writer.write(io::RecordKind::kFile, h.origin_step, io::text_payload(fields));
    const std::size_t nw = h.weights.size();
    std::vector<std::uint32_t> column;
    for (const FrameRows& frame : rows.frames) {
        const std::size_t n = frame.rows.size();
        io::Bytes payload;
        io::ByteWriter out(payload);
        out.put(frame.window);
        out.put(static_cast<std::uint8_t>(nw));
        out.put(io::checked_cast<std::uint32_t>(n, "rows of a frame"));
        const auto pack_field = [&](auto field) {
            column.resize(n);
            for (std::size_t i = 0; i < n; ++i) {
                column[i] = field(frame.rows[i]);
            }
            put_column(column, out.buffer());
        };
        pack_field([](const RiskRow& r) { return r.a; });
        pack_field([](const RiskRow& r) { return r.b; });
        pack_field([](const RiskRow& r) { return r.lraw; });
        pack_field([](const RiskRow& r) { return r.delay; });
        pack_field([](const RiskRow& r) { return static_cast<std::uint32_t>(r.nanc); });
        pack_field([](const RiskRow& r) { return static_cast<std::uint32_t>(r.nanc_pre + 1); });
        pack_field([](const RiskRow& r) {
            return static_cast<std::uint32_t>(r.dsum | (r.lab << 2U) | (r.loop << 4U) | (r.hit << 5U) | (r.stable << 6U));
        });
        out.put_array(std::span<const double>(frame.rf));
        out.put_array(std::span<const double>(frame.r2));
        writer.write(io::RecordKind::kRiskRows, frame.step, payload);
    }
    writer.flush();
}

RowsHeader read_rows_file(const std::filesystem::path& path, const std::function<void(FrameRows&&)>& on_frame) {
    return read_rows_file(path, [](const RowsHeader&) {}, on_frame);
}

RowsHeader read_rows_file(const std::filesystem::path& path, const std::function<void(const RowsHeader&)>& on_header,
                          const std::function<void(FrameRows&&)>& on_frame) {
    io::RecordReader reader(path);
    const std::optional<io::Record> file = reader.next();
    if (!file || file->kind != io::RecordKind::kFile) {
        throw io::FormatError(std::format("{} does not start with a FILE record", path.string()));
    }
    const std::string_view text = io::as_text(file->payload);
    if (io::field_value(text, "format") != io::kFormatName || io::field_value(text, "role") != kRole ||
        io::field_value(text, "rows_version") != kRowsVersion) {
        throw io::FormatError(std::format("{} is not a risk_rows file of version {}", path.string(), kRowsVersion));
    }
    RowsHeader h;
    h.run = io::field_value(text, "run");
    h.ages = parse_list(text, "ages", path);
    h.half = parse_field<double>(text, "half", path);
    h.horizon = parse_field<double>(text, "horizon", path);
    h.weights = parse_list(text, "weights", path);
    h.origin_step = parse_field<std::uint64_t>(text, "origin_step", path);
    h.horizon_steps = parse_field<std::uint64_t>(text, "horizon_steps", path);
    h.dt = parse_field<double>(text, "dt", path);
    h.chains = parse_field<std::size_t>(text, "chains", path);
    h.motifs = parse_field<std::size_t>(text, "motifs", path);
    h.beads = parse_field<std::size_t>(text, "beads", path);
    h.frames = parse_field<std::size_t>(text, "frames", path);
    h.rows = parse_field<std::size_t>(text, "rows", path);
    h.checks.frames = h.frames;
    h.checks.rows = h.rows;
    h.checks.events = parse_field<std::size_t>(text, "events", path);
    h.checks.mismatched_frames = parse_field<std::size_t>(text, "mismatched_frames", path);
    h.checks.reference_rows = parse_field<std::size_t>(text, "reference_rows", path);
    h.checks.reference_worst = parse_field<double>(text, "reference_worst", path);
    h.checks.tree_rows = parse_field<std::size_t>(text, "tree_rows", path);
    h.checks.tree_worst = parse_field<double>(text, "tree_worst", path);
    h.checks.rayleigh_worst = parse_field<double>(text, "rayleigh_worst", path);
    h.checks.largest_component = parse_field<std::size_t>(text, "largest_component", path);
    const std::size_t nw = h.weights.size();
    on_header(h);

    std::size_t frames = 0;
    std::size_t rows = 0;
    std::vector<std::uint32_t> column;
    while (const std::optional<io::Record> record = reader.next()) {
        if (record->kind != io::RecordKind::kRiskRows) {
            throw io::FormatError(std::format("{}: unexpected {} record", path.string(), io::record_kind_name(record->kind)));
        }
        io::ByteReader in(record->payload);
        FrameRows frame;
        frame.step = record->step;
        frame.window = in.get<std::uint8_t>();
        if (in.get<std::uint8_t>() != nw || frame.window >= h.ages.size()) {
            throw io::FormatError(std::format("{}: the frame at step {} does not fit the header", path.string(), frame.step));
        }
        const std::size_t n = in.get<std::uint32_t>();
        frame.rows.resize(n);
        column.resize(n);
        const auto unpack_field = [&](auto assign) {
            io::unpack(in, column);
            for (std::size_t i = 0; i < n; ++i) {
                assign(frame.rows[i], column[i]);
            }
        };
        unpack_field([](RiskRow& r, std::uint32_t v) { r.a = v; });
        unpack_field([](RiskRow& r, std::uint32_t v) { r.b = v; });
        unpack_field([](RiskRow& r, std::uint32_t v) { r.lraw = v; });
        unpack_field([](RiskRow& r, std::uint32_t v) { r.delay = v; });
        unpack_field([](RiskRow& r, std::uint32_t v) { r.nanc = static_cast<std::uint16_t>(v); });
        unpack_field([](RiskRow& r, std::uint32_t v) { r.nanc_pre = static_cast<std::int16_t>(static_cast<int>(v) - 1); });
        unpack_field([](RiskRow& r, std::uint32_t v) {
            r.dsum = static_cast<std::uint8_t>(v & 3U);
            r.lab = static_cast<std::uint8_t>((v >> 2U) & 3U);
            r.loop = static_cast<std::uint8_t>((v >> 4U) & 1U);
            r.hit = static_cast<std::uint8_t>((v >> 5U) & 1U);
            r.stable = static_cast<std::uint8_t>((v >> 6U) & 1U);
        });
        frame.rf.resize(n * nw);
        frame.r2.resize(n * nw);
        in.get_array(std::span<double>(frame.rf));
        in.get_array(std::span<double>(frame.r2));
        if (in.remaining() != 0) {
            throw io::FormatError(std::format("{}: the frame at step {} has trailing bytes", path.string(), frame.step));
        }
        rows += n;
        ++frames;
        on_frame(std::move(frame));
    }
    if (!reader.stop_reason().empty()) {
        throw io::FormatError(std::format("{}: {}", path.string(), reader.stop_reason()));
    }
    if (frames != h.frames || rows != h.rows) {
        throw io::FormatError(std::format("{}: {} frames and {} rows, the header says {} and {}", path.string(), frames,
                                          rows, h.frames, h.rows));
    }
    return h;
}

std::string weight_tag(double w) {
    std::string text = std::format("{}", w);
    std::string out;
    for (const char c : text) {
        if (c != '.') {
            out += c;
        }
    }
    return out;
}

void write_rows_npy(const std::filesystem::path& dir, const RunRows& rows) {
    std::filesystem::create_directories(dir);
    std::size_t n = 0;
    for (const FrameRows& frame : rows.frames) {
        n += frame.rows.size();
    }
    const auto column = [&](const char* name, const char* descr, auto value) {
        using T = decltype(value(std::declval<const FrameRows&>(), std::size_t{0}));
        std::vector<T> data;
        data.reserve(n);
        for (const FrameRows& frame : rows.frames) {
            for (std::size_t i = 0; i < frame.rows.size(); ++i) {
                data.push_back(value(frame, i));
            }
        }
        io::write_npy(dir / (std::string(name) + ".npy"), descr, data.size(), data.data(), data.size() * sizeof(T));
    };
    column("step", "<i8", [](const FrameRows& f, std::size_t) { return static_cast<std::int64_t>(f.step); });
    column("win", "|i1", [](const FrameRows& f, std::size_t) { return static_cast<std::int8_t>(f.window); });
    column("a", "<i4", [](const FrameRows& f, std::size_t i) { return static_cast<std::int32_t>(f.rows[i].a); });
    column("b", "<i4", [](const FrameRows& f, std::size_t i) { return static_cast<std::int32_t>(f.rows[i].b); });
    column("dsum", "|i1", [](const FrameRows& f, std::size_t i) { return static_cast<std::int8_t>(f.rows[i].dsum); });
    column("lab", "|i1", [](const FrameRows& f, std::size_t i) { return static_cast<std::int8_t>(f.rows[i].lab); });
    column("nanc", "<i2", [](const FrameRows& f, std::size_t i) { return static_cast<std::int16_t>(f.rows[i].nanc); });
    column("loop", "|b1", [](const FrameRows& f, std::size_t i) { return f.rows[i].loop; });
    column("Lraw", "<i4", [](const FrameRows& f, std::size_t i) { return static_cast<std::int32_t>(f.rows[i].lraw); });
    for (std::size_t k = 0; k < rows.params.weights.size(); ++k) {
        const std::string tag = weight_tag(rows.params.weights[k]);
        column(("Rf_" + tag).c_str(), "<f8",
               [k](const FrameRows& f, std::size_t i) { return f.rf[k * f.rows.size() + i]; });
        column(("R2_" + tag).c_str(), "<f8",
               [k](const FrameRows& f, std::size_t i) { return f.r2[k * f.rows.size() + i]; });
        if (rows.params.shortest) {
            column(("D2_" + tag).c_str(), "<f8",
                   [k](const FrameRows& f, std::size_t i) { return f.d2[k * f.rows.size() + i]; });
        }
    }
    column("hit", "|b1", [](const FrameRows& f, std::size_t i) { return f.rows[i].hit; });
    column("nanc_pre", "<i2", [](const FrameRows& f, std::size_t i) { return f.rows[i].nanc_pre; });
    column("stable", "|b1", [](const FrameRows& f, std::size_t i) { return f.rows[i].stable; });
    column("delay", "<i4", [](const FrameRows& f, std::size_t i) { return static_cast<std::int32_t>(f.rows[i].delay); });
}

}  // namespace mnemo::analysis::risk

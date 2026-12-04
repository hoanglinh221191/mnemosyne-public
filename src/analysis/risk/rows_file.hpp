#pragma once

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <string>
#include <vector>

#include "analysis/risk/risk_rows.hpp"

namespace mnemo::analysis::risk {

// risk_rows.mnm, one per run, in the record format of every MNEMOSYNE file (io/record.hpp, CRC-32C checked):
//   FILE       key=value text: format, version, role risk_rows, the run, the windows, w, the frame origin and the
//              horizon in steps, dt, the run's size, the counts and every check of RowChecks
//   RISK_ROWS  one per frame, its step in the header:
//                u8 window, u8 number of w, u32 rows,
//                packed columns (io/bitpack.hpp): a, b, lraw, delay, nanc, nanc_pre + 1,
//                  flags = dsum | lab << 2 | loop << 4 | hit << 5 | stable << 6,
//                f64 rf[w][rows], then f64 r2[w][rows], as computed (no rounding).
struct RowsHeader {
    std::string run;
    std::vector<double> ages;
    double half = 0.0;
    double horizon = 0.0;
    std::vector<double> weights;
    std::uint64_t origin_step = 0;
    std::uint64_t horizon_steps = 0;
    double dt = 0.0;
    std::size_t chains = 0;
    std::size_t motifs = 0;
    std::size_t beads = 0;
    std::size_t frames = 0;
    std::size_t rows = 0;
    RowChecks checks;
};

[[nodiscard]] RowsHeader header_of(const RunRows& rows);

void write_rows_file(const std::filesystem::path& path, const RunRows& rows);

// Reads the header, then hands each frame to on_frame in file order. Throws io::FormatError for a damaged or
// truncated file, or one whose frame or row counts disagree with its header.
RowsHeader read_rows_file(const std::filesystem::path& path, const std::function<void(FrameRows&&)>& on_frame);

// The same, with on_header called once with the header before the first frame.
RowsHeader read_rows_file(const std::filesystem::path& path, const std::function<void(const RowsHeader&)>& on_header,
                          const std::function<void(FrameRows&&)>& on_frame);

// The same rows as one .npy file per column in `dir`, for numpy: step (<i8), win (|i1), a, b (<i4), dsum, lab (|i1),
// nanc (<i2), loop (|b1), Lraw (<i4), Rf_<w> and R2_<w> (<f8; w without its point, 0.75 -> 075), hit (|b1), nanc_pre
// (<i2), stable (|b1), delay (<i4); with RowParams::shortest also D2_<w> (<f8), never in risk_rows.mnm.
void write_rows_npy(const std::filesystem::path& dir, const RunRows& rows);

// "075" for 0.75, "13" for 1.3: the column suffix of w.
[[nodiscard]] std::string weight_tag(double w);

}  // namespace mnemo::analysis::risk

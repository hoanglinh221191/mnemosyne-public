#pragma once

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "analysis/clusters.hpp"
#include "analysis/order_events.hpp"
#include "analysis/run_reader.hpp"
#include "cli/options.hpp"
#include "io/frame_codec.hpp"

namespace mnemo::app {

// The order-event options as they apply to a run: -order-contact 0 is the run's R_link, and without -order-quench
// the quench is the start of the run (step 0 of a new run, the checkpoint that a -from run started from).
[[nodiscard]] analysis::ClusterParams cluster_params(const cli::Options& options, const analysis::RunInfo& info);
[[nodiscard]] analysis::OrderThresholds order_thresholds(const cli::Options& options) noexcept;
[[nodiscard]] double quench_time(const cli::Options& options, const analysis::RunInfo& info) noexcept;

// Axes a cluster wraps around, "x", "xz", ..., or "none".
[[nodiscard]] std::string wrap_text(std::uint8_t wraps);

// The runs of -order-survival and -order-thresholds: the subdirectories of a directory that hold a traj.mnm, in name
// order (or the directory itself when none does and it holds one), or the directories a file lists, one per line
// with # comments, relative to the file's directory.
[[nodiscard]] std::vector<std::filesystem::path> order_run_directories(const std::filesystem::path& source);

// A CSV field, quoted when it holds a comma, a quote or a line break.
[[nodiscard]] std::string csv_field(const std::string& text);

// The aligned clusters and the order event part of -analyze (docs/analysis.md, "Order events"):
//   clusters.csv       per frame: the largest aligned cluster, how many clusters qualify, and the shuffle null
//   cluster_list.csv   per frame: every aligned cluster of two or more O motifs
//   order_event.csv    the run's T_order or censoring time, from the quench, with -order-size
// With -order-object component the order event is that of the O-O components (ComponentTables), and these tables
// seek none.
class OrderTables {
public:
    // `info` must outlive the tables.
    OrderTables(const std::filesystem::path& out, const analysis::RunInfo& info, const cli::Options& options);

    // Frames in order of time.
    void add(const io::Frame& frame);

    // Writes order_event.csv (with -order-size) and returns a summary line.
    [[nodiscard]] std::string finish();

private:
    std::filesystem::path out_;
    const analysis::RunInfo& info_;
    analysis::ClusterParams params_;
    analysis::OrderThresholds thresholds_;
    double quench_ = 0.0;
    std::size_t shuffles_ = 0;
    analysis::OrderEventTracker tracker_;
    std::ofstream frames_;
    std::ofstream list_;
    std::size_t frame_count_ = 0;
    std::size_t above_null_ = 0;  // frames whose largest cluster exceeds the null's 99 % size
    std::size_t largest_ = 0;     // the largest cluster of any frame
    double largest_time_ = 0.0;
    bool aligned_events_ = true;  // order events follow aligned clusters (-order-object aligned)
};

}  // namespace mnemo::app

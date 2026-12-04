#pragma once

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "analysis/components.hpp"
#include "analysis/order_events.hpp"
#include "analysis/run_reader.hpp"
#include "cli/options.hpp"
#include "io/frame_codec.hpp"

namespace mnemo::app {

// The O-O components that qualify for an order event on them: at least `size` motifs, and Pbar2 above the null.
// The objects point into `found`, which must outlive them.
[[nodiscard]] std::vector<analysis::TrackedObject> oriented_components(const analysis::OComponents& found,
                                                                       std::size_t size);

// The O-O components and their order event, the part of -analyze that -order-object component adds
// (docs/analysis.md, "O-O components and the endpoint family"):
//   components.csv      per frame: the components, the largest with its Pbar2 and null, how many qualify
//   component_list.csv  per frame: every component of two or more motifs
//   order_event.csv     the run's T_order or censoring time, from the quench, with -order-size
class ComponentTables {
public:
    // `info` must outlive the tables.
    ComponentTables(const std::filesystem::path& out, const analysis::RunInfo& info, const cli::Options& options);

    // Frames in order of time.
    void add(const io::Frame& frame);

    // Writes order_event.csv (with -order-size) and returns a summary line.
    [[nodiscard]] std::string finish();

private:
    std::filesystem::path out_;
    const analysis::RunInfo& info_;
    analysis::OrderThresholds thresholds_;
    double quench_ = 0.0;
    std::size_t shuffles_ = 0;
    analysis::OrderEventTracker tracker_;
    std::ofstream frames_;
    std::ofstream list_;
    std::size_t frame_count_ = 0;
    std::size_t oriented_frames_ = 0;  // frames whose largest component passes the orientation test
    std::size_t largest_ = 0;          // the largest component of any frame
    double largest_time_ = 0.0;
};

}  // namespace mnemo::app

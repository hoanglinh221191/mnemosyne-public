#pragma once

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include "analysis/density_profile.hpp"
#include "cli/options.hpp"
#include "io/frame_codec.hpp"
#include "model/topology.hpp"

namespace mnemo::app {

// The density profile part of -analyze (docs/analysis.md):
//   phase_densities.csv   per frame: slab centre and resultant, dense and dilute densities of beads,
//                         stickers and O stickers, equimolar thickness
//   density_profile.csv   the profile along z from the slab centre, averaged over the frames of -frames
class DensityTables {
public:
    // frame_count: the number of intact frames, which -frames selects from.
    DensityTables(const std::filesystem::path& out, const model::Topology& topology, const cli::Options& options,
                  std::size_t frame_count);

    // Frames must come in order, `index` counting from 0. Returns the frame's phase row; `windows`, when given,
    // receives each bead's window (analysis::DensityProfile::add).
    analysis::PhaseRow add(std::size_t index, const io::Frame& frame, std::vector<std::uint8_t>* windows = nullptr);

    // Writes density_profile.csv and returns a summary line.
    [[nodiscard]] std::string finish();

private:
    std::filesystem::path out_;
    analysis::DensityProfile profile_;
    std::vector<std::uint8_t> averaged_;  // per frame index: 1 when -frames selects it
    std::ofstream phases_;
};

}  // namespace mnemo::app

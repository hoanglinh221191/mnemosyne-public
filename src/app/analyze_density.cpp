#include "app/analyze_density.hpp"

#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>

#include "app/frame_range.hpp"

namespace mnemo::app {
namespace {

std::ofstream open_table(const std::filesystem::path& path, std::string_view header) {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error(std::format("cannot write {}", path.string()));
    }
    out << header << '\n';
    return out;
}

std::string number(double value) { return std::isnan(value) ? std::string("nan") : std::format("{:.10g}", value); }

analysis::DensityProfileOptions profile_options(const cli::Options& options) {
    return {options.profile_bin, options.dense_window, options.dilute_window};
}

}  // namespace

DensityTables::DensityTables(const std::filesystem::path& out, const model::Topology& topology,
                             const cli::Options& options, std::size_t frame_count)
    : out_(out),
      profile_(topology, profile_options(options)),
      averaged_(frame_count, 0),
      phases_(open_table(out / "phase_densities.csv",
                         "step,time,centre,resultant,dense,dilute,thickness,dense_stickers,dilute_stickers,"
                         "dense_o,dilute_o")) {
    for (const std::size_t index : indices_in(parse_frame_range(options.frames, "-frames"), frame_count)) {
        averaged_[index] = 1;
    }
}

analysis::PhaseRow DensityTables::add(std::size_t index, const io::Frame& frame, std::vector<std::uint8_t>* windows) {
    const bool average = index < averaged_.size() && averaged_[index] != 0;
    const analysis::PhaseRow row = profile_.add(frame, average, windows);
    phases_ << std::format("{},{},{},{},{},{},{},{},{},{},{}\n", row.step, number(row.time), number(row.centre.z),
                           number(row.centre.resultant), number(row.dense.beads), number(row.dilute.beads),
                           number(row.thickness), number(row.dense.stickers), number(row.dilute.stickers),
                           number(row.dense.o_stickers), number(row.dilute.o_stickers));
    return row;
}

std::string DensityTables::finish() {
    phases_.flush();
    std::ofstream table = open_table(out_ / "density_profile.csv", "z,rho,rho_stickers,rho_o,s");
    for (const analysis::ProfileBin& bin : profile_.averaged()) {
        const double s = bin.density.stickers > 0.0 ? bin.density.o_stickers / bin.density.stickers
                                                    : std::numeric_limits<double>::quiet_NaN();
        table << std::format("{},{},{},{},{}\n", number(bin.z), number(bin.density.beads),
                             number(bin.density.stickers), number(bin.density.o_stickers), number(s));
    }
    if (profile_.averaged_frames() == 0) {
        return "density profile: -frames selects no frame";
    }
    const analysis::PhaseRow phases = profile_.averaged_phases();
    const analysis::InterfaceFit fit = profile_.fit();
    return std::format("density profile over {} frames: dense {:.4g} and dilute {:.4g} sigma^-3 (windows {:.3g} and "
                       "{:.3g} sigma), equimolar thickness {:.4g} sigma; tanh fit from {} bins: half-thickness {:.4g}, "
                       "width {:.3g} sigma",
                       profile_.averaged_frames(), phases.dense.beads, phases.dilute.beads, profile_.dense_window(),
                       profile_.dilute_window(), phases.thickness, fit.bins, fit.position, fit.width);
}

}  // namespace mnemo::app

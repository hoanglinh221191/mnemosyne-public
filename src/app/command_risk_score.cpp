// -risk-score: locked models of the second link scored on new systems (docs/analysis.md, "-risk-score"). Each
// subdirectory of the input is a system; its rows files (sorted) are the replicas of the bootstrap, which draws the
// same resamples for every system. Writes score.json, and score.json.sha256 beside it, in -out.
#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "analysis/risk/risk_score.hpp"
#include "app/commands.hpp"
#include "app/risk_paths.hpp"
#include "core/output.hpp"
#include "exec/executor.hpp"
#include "io/json.hpp"
#include "io/npy.hpp"
#include "io/sha256.hpp"
#include "stats/bootstrap.hpp"

namespace mnemo::app {
namespace {

double parse_number(std::string_view text, std::string_view option) {
    double value = 0.0;
    const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), value);
    if (error != std::errc{} || end != text.data() + text.size()) {
        throw std::invalid_argument(std::format("{}: \"{}\" is not a number", option, text));
    }
    return value;
}

// "A:B,C:D": the O/E band and the slope band.
void parse_bands(std::string_view text, analysis::risk::ScoreParams& params) {
    const std::size_t comma = text.find(',');
    const auto band = [&](std::string_view part) {
        const std::size_t colon = part.find(':');
        if (colon == std::string_view::npos) {
            throw std::invalid_argument(std::format("-risk-bands: \"{}\" is not A:B", part));
        }
        const std::array<double, 2> b{parse_number(part.substr(0, colon), "-risk-bands"),
                                      parse_number(part.substr(colon + 1), "-risk-bands")};
        if (!(b[0] < b[1])) {
            throw std::invalid_argument(std::format("-risk-bands: \"{}\" is empty", part));
        }
        return b;
    };
    if (comma == std::string_view::npos) {
        throw std::invalid_argument("-risk-bands: two bands, A:B,C:D");
    }
    params.oe_band = band(text.substr(0, comma));
    params.b_band = band(text.substr(comma + 1));
}

}  // namespace

int run_risk_score(const cli::Options& options) {
    const auto start = std::chrono::steady_clock::now();
    analysis::risk::ScoreParams params;
    params.rmin = options.risk.rmin;
    params.min_events = options.risk.min_events;
    parse_bands(options.risk.bands, params);

    // The lock: its hash file first, then its fits.
    const std::filesystem::path coef_path = options.risk.coef;
    const std::filesystem::path coef_hash_path = io::check_sha256_file(coef_path);
    const std::string coef_sha256 = io::sha256_file(coef_path);
    io::Json coef;
    {
        std::ifstream in(coef_path, std::ios::binary);
        const std::string text{std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
        coef = io::parse_json(text);
    }
    const analysis::risk::LockedFits fits = analysis::risk::read_locked_fits(coef);

    // Systems and their replicas.
    std::vector<analysis::risk::ScoreSystem> systems;
    const std::filesystem::path root = options.risk.input;
    if (!std::filesystem::is_directory(root)) {
        throw std::invalid_argument(std::format("-risk-score: {} is not a directory", root.string()));
    }
    std::vector<std::filesystem::path> dirs;
    for (const std::filesystem::directory_entry& entry : std::filesystem::directory_iterator(root)) {
        if (entry.is_directory()) {
            dirs.push_back(entry.path());
        }
    }
    std::sort(dirs.begin(), dirs.end());
    for (const std::filesystem::path& dir : dirs) {
        analysis::risk::ScoreSystem system;
        system.name = dir.filename().string();
        for (const std::filesystem::path& file : risk_rows_files(dir)) {
            analysis::risk::RowsInput input;
            input.path = file;
            input.name = (dir.filename() / file.lexically_relative(dir)).generic_string();
            system.replicas.push_back(std::move(input));
        }
        systems.push_back(std::move(system));
    }
    if (systems.empty()) {
        throw std::invalid_argument(std::format("-risk-score: {} has no system subdirectory", root.string()));
    }
    const std::size_t nrep = systems.front().replicas.size();
    for (const analysis::risk::ScoreSystem& system : systems) {
        if (system.replicas.size() != nrep) {
            throw std::invalid_argument(std::format("-risk-score: system {} has {} replicas, {} has {}: the bootstrap "
                                                    "draws the same resamples for every system",
                                                    systems.front().name, nrep, system.name, system.replicas.size()));
        }
    }

    // The resamples.
    io::Json result = io::Json::object();
    if (const io::Json* lock = coef.find("lock_sha256"); lock != nullptr) {
        result.set("lock_sha256", *lock);
    }
    result.set("coef_sha256", coef_sha256);
    std::size_t nboot = 0;
    std::vector<double> counts;
    if (!options.risk.boot_indices.empty()) {
        const io::NpyIntegers indices = io::read_npy_integers(options.risk.boot_indices);
        if (indices.shape.size() != 2 || indices.shape[1] != nrep || indices.shape[0] == 0) {
            throw std::invalid_argument(std::format("-boot-indices: a matrix of resamples x {} replicas is needed",
                                                    nrep));
        }
        nboot = indices.shape[0];
        counts = analysis::risk::bootstrap_counts(indices.values, nboot, nrep);
        result.set("nboot", static_cast<std::uint64_t>(nboot));
        io::Json source = io::Json::object();
        source.set("file", std::filesystem::path(options.risk.boot_indices).filename().string());
        source.set("sha256", io::sha256_file(options.risk.boot_indices));
        result.set("boot_indices", std::move(source));
    } else {
        nboot = options.risk.boot;
        const std::vector<std::uint32_t> drawn = stats::philox_bootstrap_indices(options.seed, nboot, nrep);
        const std::vector<std::int64_t> indices(drawn.begin(), drawn.end());
        counts = analysis::risk::bootstrap_counts(indices, nboot, nrep);
        result.set("nboot", static_cast<std::uint64_t>(nboot));
        result.set("seed", options.seed);
        result.set("generator", "philox4x32-10, Lemire's bounded draw (docs/analysis.md, \"-risk-score\")");
    }
    result.set("r_min", params.rmin);
    result.set("bands", io::Json::array_of(std::vector<double>{params.oe_band[0], params.oe_band[1],
                                                               params.b_band[0], params.b_band[1]}));
    result.set("min_events_T2", static_cast<std::uint64_t>(params.min_events));
    {
        io::Json list = io::Json::object();
        for (const analysis::risk::ScoreSystem& system : systems) {
            io::Json files = io::Json::array();
            for (const analysis::risk::RowsInput& input : system.replicas) {
                files.push(input.name);
            }
            list.set(system.name, std::move(files));
        }
        result.set("replicas", std::move(list));
    }
    if (!options.quiet) {
        print_line("risk score: {} systems of {} replicas, {} resamples, coefficients {} (sha256 {}, checked against "
                   "{})",
                   systems.size(), nrep, nboot, coef_path.generic_string(), coef_sha256,
                   coef_hash_path.filename().string());
    }

    exec::Executor executor(std::max<std::size_t>(1, options.threads));
    io::Json by_w = io::Json::object();
    for (std::size_t k = 0; k < fits.w_keys.size(); ++k) {
        io::Json by_system = io::Json::object();
        for (const analysis::risk::ScoreSystem& system : systems) {
            const auto t0 = std::chrono::steady_clock::now();
            std::string summary;
            by_system.set(system.name,
                          analysis::risk::score_system(system, fits, k, counts, nboot, params, executor, &summary));
            if (!options.quiet) {
                print_line("risk score: w {} {}: {} ({:.1f} s)", fits.w_keys[k], system.name, summary,
                           std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
            }
        }
        by_w.set(fits.w_keys[k], std::move(by_system));
    }

    if (!options.risk.claim.empty()) {
        const std::string& claim = options.risk.claim;
        const std::size_t colon = claim.find(':');
        if (colon == std::string::npos) {
            throw std::invalid_argument("-risk-claim: W:SYSTEM");
        }
        const std::string w_key = claim.substr(0, colon);
        const std::string replicate = claim.substr(colon + 1);
        const io::Json* at_w = by_w.find(w_key);
        if (at_w == nullptr) {
            throw std::invalid_argument(std::format("-risk-claim: no w {} among the locked fits", w_key));
        }
        if (at_w->find(replicate) == nullptr) {
            throw std::invalid_argument(std::format("-risk-claim: no system {}", replicate));
        }
        io::Json block = io::Json::object();
        block.set("w", w_key);
        block.set("replicate", replicate);
        bool all = true;
        for (const auto& [name, scored] : at_w->members()) {
            const std::string& decision = scored.at("T1").at("decision").string();
            block.set(name, decision);
            all = all && decision == "PASS";
        }
        const bool replicate_passes = at_w->at(replicate).at("T1").at("decision").string() == "PASS";
        block.set("claim_supported", all);
        block.set("read_as_description_only", !replicate_passes);
        result.set("by_w", std::move(by_w));
        result.set("transfer_claim", std::move(block));
    } else {
        result.set("by_w", std::move(by_w));
    }

    std::filesystem::create_directories(options.out_dir);
    const std::filesystem::path path = std::filesystem::path(options.out_dir) / "score.json";
    {
        std::ofstream out(path, std::ios::binary);
        out << result.dump() << '\n';
        if (!out) {
            throw std::runtime_error(std::format("cannot write {}", path.string()));
        }
    }
    io::write_sha256_file(path);
    if (!options.quiet) {
        if (const io::Json* claim = result.find("transfer_claim"); claim != nullptr) {
            print_line("risk score: transfer claim at w {}: supported {}, description only {}",
                       claim->at("w").string(), claim->at("claim_supported").boolean(),
                       claim->at("read_as_description_only").boolean());
        }
        print_line("risk score: wrote {} (sha256 {}) in {:.1f} s", path.generic_string(), io::sha256_file(path),
                   std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
    }
    return 0;
}

}  // namespace mnemo::app

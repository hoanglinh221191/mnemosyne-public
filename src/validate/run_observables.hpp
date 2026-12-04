#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "io/graph_codec.hpp"
#include "stickers/reactions.hpp"
#include "validate/statistics.hpp"

namespace mnemo::validate {

// What a replay of events.mnm reports about the state after each step.
class StateObserver {
public:
    virtual ~StateObserver() = default;
    // The graph and motif states where the log starts.
    virtual void start(const io::GraphSnapshot& graph) = 0;
    virtual void apply(const stickers::ReactionEvent& event) = 0;
    [[nodiscard]] virtual std::span<const double> values() const noexcept = 0;
};

// Replays events.mnm and returns one unit per block of the steps [first, end) cut into `blocks` equal parts:
// the mean over the block's steps of the observer's values for the state after each step (with every event
// stamped with that step). Throws std::runtime_error when the log ends early or does not reach `end`.
[[nodiscard]] UnitTable integrate_events(const std::filesystem::path& events, std::uint64_t first, std::uint64_t end,
                                         std::size_t blocks, StateObserver& observer);

// Test T4: the states of motifs 0 and 1 and their edge, one-hot over 8 columns indexed z_0 + 2 z_1 + 4 bound.
class PairStates final : public StateObserver {
public:
    void start(const io::GraphSnapshot& graph) override;
    void apply(const stickers::ReactionEvent& event) override;
    [[nodiscard]] std::span<const double> values() const noexcept override { return values_; }

private:
    void update() noexcept;

    std::array<std::uint8_t, 2> z_{};
    bool bound_ = false;
    std::array<double, 8> values_{};
};

// Tests T5 and T6, every motif O and no switching: the ladders (connected parts of the graph, paths or
// rings since no motif has more than two partners) by size. Columns n - 1 for open ladders of n = 1 .. max
// motifs (n = 1: free motifs) and column max for longer ones; columns max + n - 2 for rings of n = 3 .. max
// motifs and column 2 max - 1 for longer rings.
class LadderCounts final : public StateObserver {
public:
    explicit LadderCounts(std::size_t max_length);

    void start(const io::GraphSnapshot& graph) override;
    void apply(const stickers::ReactionEvent& event) override;
    [[nodiscard]] std::span<const double> values() const noexcept override { return values_; }

    [[nodiscard]] static std::size_t open_column(std::size_t n, std::size_t max_length) noexcept {
        return std::min(n, max_length + 1) - 1;
    }
    [[nodiscard]] static std::size_t ring_column(std::size_t n, std::size_t max_length) noexcept {
        return max_length + std::min(n, max_length + 1) - 2;
    }

private:
    struct Part {
        std::size_t size = 0;
        bool ring = false;
        std::uint32_t id = 0;  // its smallest motif
    };

    [[nodiscard]] Part part_of(std::uint32_t motif) const noexcept;
    void count(const Part& part, double sign) noexcept;

    std::size_t max_length_;
    std::vector<std::array<std::uint32_t, 2>> partners_;
    std::vector<double> values_;
};

// Tests T5 and T6: the straightness -e_prev . e_next of the inner motifs of open O ladders of 3 and of 4
// motifs, from the frames of traj.mnm with steps in [first, end), cut into `blocks` by step. Per block, sums
// over its frames: the count of such inner motifs, the sum of their straightness and the count above 0.5,
// for ladders of 3 and then of 4 motifs.
[[nodiscard]] UnitTable ladder_straightness(const std::filesystem::path& traj, std::uint64_t first, std::uint64_t end,
                                            std::size_t blocks);

// The rows of energy.mnm, every value as a double (u64 columns converted).
struct EnergyTable {
    std::vector<std::string> names;
    std::vector<std::vector<double>> rows;

    // Throws std::out_of_range for an unknown column.
    [[nodiscard]] std::size_t column(std::string_view name) const;
};

[[nodiscard]] EnergyTable read_energy(const std::filesystem::path& path);

}  // namespace mnemo::validate

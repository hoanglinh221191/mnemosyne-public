#pragma once

#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

#include "io/graph_codec.hpp"
#include "stickers/graph.hpp"
#include "stickers/reactions.hpp"

namespace mnemo::analysis {

// Bond statistics from the reaction log (plan v02, section 7, "memory"), replayed event by event:
//  - lifetimes of the bonds made during the log, with the bonds still present at its end right-censored, as
//    a Kaplan-Meier survival function; bonds already present when the log starts have no known birth and are
//    left out of it;
//  - for each age t_w, the bonds present after t_w steps, and at t_w + t the fraction of them bonded without
//    a break since t_w (continuous survival) and the fraction bonded at all (occupancy: rebinding counts).
// Steps follow the event log: the state after `step` steps includes every event of that step.
class BondAnalysis {
public:
    struct SurvivalRow {
        std::uint64_t lifetime = 0;  // steps
        std::size_t at_risk = 0;     // bonds that lasted at least this long, ended or censored
        std::size_t ended = 0;       // bonds that ended at exactly this lifetime
        double survival = 1.0;       // Kaplan-Meier S(lifetime)
    };

    struct MemoryRow {
        std::uint64_t age = 0;  // t_w, steps
        std::uint64_t lag = 0;  // t, steps
        std::size_t bonds = 0;  // present at t_w
        double continuous = 0.0;
        double occupancy = 0.0;
    };

    struct Summary {
        std::size_t initial = 0;    // present when the log starts: birth unknown
        std::size_t completed = 0;  // made and broken during the log
        std::size_t censored = 0;   // made during the log, still present at its end
        std::uint64_t links = 0;
        std::uint64_t unlinks = 0;
        double mean_completed = 0.0;  // steps
        double restricted_mean = 0.0; // area under the Kaplan-Meier curve up to the last ended lifetime, steps
    };

    // ages and lags in steps; a memory row is made for every age reached and every lag within the log.
    BondAnalysis(std::size_t motifs, std::vector<std::uint64_t> ages, std::vector<std::uint64_t> lags);

    // A GRAPH record: the first sets the graph, later ones (segment starts) must match the replayed graph.
    void graph(std::uint64_t step, const io::GraphSnapshot& snapshot);
    // An accepted event, in the order applied; throws io::FormatError when it cannot apply to the graph.
    void event(const stickers::ReactionEvent& event);
    // Ends the log at `end_step`, the last step it covers.
    void finish(std::uint64_t end_step);

    [[nodiscard]] std::vector<SurvivalRow> survival() const;
    [[nodiscard]] const std::vector<MemoryRow>& memory() const noexcept { return memory_; }
    [[nodiscard]] Summary summary() const;

private:
    struct Age {
        std::uint64_t step = 0;
        bool taken = false;
        std::vector<std::uint64_t> bonds;  // edge keys, sorted
        std::vector<std::uint8_t> broken;
        std::size_t broken_count = 0;
    };

    struct Point {
        std::uint64_t step = 0;
        std::size_t age = 0;
        std::uint64_t lag = 0;  // 0: take the age's bonds
    };

    void evaluate_before(std::uint64_t step);
    void evaluate(const Point& point);

    stickers::StickerState state_;
    bool started_ = false;
    std::unordered_map<std::uint64_t, std::uint64_t> born_;  // open bonds made during the log -> step
    std::vector<std::uint64_t> completed_;
    std::vector<std::uint64_t> censored_;
    std::size_t initial_ = 0;
    std::uint64_t links_ = 0;
    std::uint64_t unlinks_ = 0;
    std::vector<Age> ages_;
    std::vector<Point> points_;  // sorted by step, then lag
    std::size_t next_point_ = 0;
    std::vector<MemoryRow> memory_;
};

}  // namespace mnemo::analysis

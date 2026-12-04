#pragma once

#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <span>
#include <string>
#include <unordered_map>
#include <vector>

#include "graph/sticker_chains.hpp"
#include "io/graph_codec.hpp"
#include "stickers/reactions.hpp"

namespace mnemo::analysis::risk {

// The reaction log of a run (events.mnm), held in memory in the order it was written, with the indices the risk
// set needs: the link events of each motif pair and the edge events between each pair of chains.
class EventLog {
public:
    // Throws io::FormatError for a damaged file and std::invalid_argument for a log that does not fit the chains.
    EventLog(const std::filesystem::path& path, const graph::StickerChains& chains);
    // The same from memory: the graph before the first event, then the events in log order.
    EventLog(io::GraphSnapshot initial, std::vector<stickers::ReactionEvent> events, const graph::StickerChains& chains);

    // Replays the log and compares the graph after every event up to steps[i] (events of that step included, as a
    // frame is written after the step) with frames[i]; also compares every GRAPH record after the first with the
    // replayed graph. steps must increase. Returns the number of frames that differ (a segment-start GRAPH record
    // that differs throws). Throws std::invalid_argument when an event cannot apply (a third partner, a missing edge).
    [[nodiscard]] std::size_t count_mismatches(std::span<const std::uint64_t> steps,
                                               std::span<const io::GraphSnapshot> frames) const;

    [[nodiscard]] std::span<const stickers::ReactionEvent> events() const noexcept { return events_; }
    [[nodiscard]] std::uint64_t step(std::uint32_t index) const noexcept { return events_[index].step; }

    // Indices of the link events of the pair {a, b}, in log order; empty when there is none.
    [[nodiscard]] std::span<const std::uint32_t> links_of(std::uint32_t a, std::uint32_t b) const noexcept;
    // Indices of the link and unlink events of edges between chains lower < upper, in log order.
    [[nodiscard]] std::span<const std::uint32_t> chain_pair_events(std::uint32_t lower, std::uint32_t upper) const noexcept;

    // The first position in `indices` (log positions in increasing order) whose event's step exceeds `step`.
    [[nodiscard]] std::size_t first_after(std::span<const std::uint32_t> indices, std::uint64_t step) const noexcept;

    [[nodiscard]] std::size_t link_count() const noexcept { return links_; }

private:
    void index(const graph::StickerChains& chains, const std::string& name);

    std::vector<stickers::ReactionEvent> events_;
    std::vector<io::GraphSnapshot> graphs_;           // GRAPH records
    std::vector<std::size_t> graph_positions_;        // events before each GRAPH record
    std::unordered_map<std::uint64_t, std::vector<std::uint32_t>> pair_links_;
    std::unordered_map<std::uint64_t, std::vector<std::uint32_t>> chain_pairs_;
    std::size_t links_ = 0;
};

}  // namespace mnemo::analysis::risk

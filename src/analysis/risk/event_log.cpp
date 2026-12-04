#include "analysis/risk/event_log.hpp"

#include <algorithm>
#include <array>
#include <format>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#include "analysis/run_reader.hpp"
#include "io/bytes.hpp"

namespace mnemo::analysis::risk {
namespace {

constexpr std::uint32_t kNone = std::numeric_limits<std::uint32_t>::max();

std::uint64_t key_of(std::uint32_t x, std::uint32_t y) noexcept {
    return (static_cast<std::uint64_t>(std::min(x, y)) << 32U) | std::max(x, y);
}

// The graph as the replay keeps it: two partner slots and a label per motif.
struct ReplayGraph {
    std::vector<std::array<std::uint32_t, 2>> partners;
    std::vector<std::uint8_t> z;

    explicit ReplayGraph(const io::GraphSnapshot& snapshot) : partners(snapshot.z.size(), {kNone, kNone}), z(snapshot.z) {
        for (const auto& edge : snapshot.edges) {
            link(edge[0], edge[1], 0);
        }
    }

    void link(std::uint32_t a, std::uint32_t b, std::uint64_t step) {
        for (const std::uint32_t m : {a, b}) {
            std::array<std::uint32_t, 2>& slots = partners[m];
            if (slots[0] == a + b - m || slots[1] == a + b - m) {
                throw std::invalid_argument(std::format("event log: edge {}-{} made twice at step {}", a, b, step));
            }
            if (slots[0] == kNone) {
                slots[0] = a + b - m;
            } else if (slots[1] == kNone) {
                slots[1] = a + b - m;
            } else {
                throw std::invalid_argument(std::format("event log: motif {} gets a third partner at step {}", m, step));
            }
        }
    }

    void unlink(std::uint32_t a, std::uint32_t b, std::uint64_t step) {
        for (const std::uint32_t m : {a, b}) {
            std::array<std::uint32_t, 2>& slots = partners[m];
            const std::uint32_t other = a + b - m;
            if (slots[0] == other) {
                slots[0] = slots[1];
                slots[1] = kNone;
            } else if (slots[1] == other) {
                slots[1] = kNone;
            } else {
                throw std::invalid_argument(std::format("event log: edge {}-{} broken at step {} but absent", a, b, step));
            }
        }
    }

    void apply(const stickers::ReactionEvent& event) {
        switch (event.kind) {
        case stickers::ReactionKind::kLink:
            link(event.a, event.b, event.step);
            break;
        case stickers::ReactionKind::kUnlink:
            unlink(event.a, event.b, event.step);
            break;
        case stickers::ReactionKind::kToO:
            z[event.a] = 1;
            break;
        case stickers::ReactionKind::kToD:
            z[event.a] = 0;
            break;
        }
    }

    [[nodiscard]] bool equals(const io::GraphSnapshot& snapshot) const {
        if (snapshot.z != z) {
            return false;
        }
        std::size_t next = 0;
        for (std::uint32_t a = 0; a < partners.size(); ++a) {
            std::uint32_t p0 = partners[a][0];
            std::uint32_t p1 = partners[a][1];
            if (p1 < p0) {
                std::swap(p0, p1);
            }
            for (const std::uint32_t b : {p0, p1}) {
                if (b == kNone || b < a) {
                    continue;
                }
                if (next >= snapshot.edges.size() || snapshot.edges[next][0] != a || snapshot.edges[next][1] != b) {
                    return false;
                }
                ++next;
            }
        }
        return next == snapshot.edges.size();
    }
};

}  // namespace

EventLog::EventLog(const std::filesystem::path& path, const graph::StickerChains& chains) {
    std::string stop;
    (void)replay_events(
        path,
        [&](std::uint64_t, const io::GraphSnapshot& graph) {
            graphs_.push_back(graph);
            graph_positions_.push_back(events_.size());
        },
        [&](const stickers::ReactionEvent& event) { events_.push_back(event); }, stop);
    if (!stop.empty()) {
        throw io::FormatError(std::format("{} ends early: {}", path.string(), stop));
    }
    if (graphs_.empty() || graph_positions_.front() != 0) {
        throw io::FormatError(std::format("{} has no GRAPH record before its first event", path.string()));
    }
    index(chains, path.string());
}

EventLog::EventLog(io::GraphSnapshot initial, std::vector<stickers::ReactionEvent> events,
                   const graph::StickerChains& chains)
    : events_(std::move(events)) {
    graphs_.push_back(std::move(initial));
    graph_positions_.push_back(0);
    index(chains, "event log");
}

void EventLog::index(const graph::StickerChains& chains, const std::string& name) {
    const std::size_t motifs = chains.motifs();
    if (graphs_.front().z.size() != motifs) {
        throw std::invalid_argument(
            std::format("{}: a graph of {} motifs for {}", name, graphs_.front().z.size(), motifs));
    }
    if (events_.size() >= kNone) {
        throw std::invalid_argument(std::format("{}: too many events to index", name));
    }
    for (std::uint32_t k = 0; k < events_.size(); ++k) {
        const stickers::ReactionEvent& event = events_[k];
        if (k > 0 && event.step < events_[k - 1].step) {
            throw std::invalid_argument(std::format("{}: event steps go back at event {}", name, k));
        }
        if (event.a >= motifs) {
            throw std::invalid_argument(std::format("{}: event on motif {} of {}", name, event.a, motifs));
        }
        if (event.kind != stickers::ReactionKind::kLink && event.kind != stickers::ReactionKind::kUnlink) {
            continue;
        }
        if (event.b >= motifs || event.b == event.a) {
            throw std::invalid_argument(
                std::format("{}: edge event {}-{} of {} motifs", name, event.a, event.b, motifs));
        }
        if (event.kind == stickers::ReactionKind::kLink) {
            pair_links_[key_of(event.a, event.b)].push_back(k);
            ++links_;
        }
        const std::uint32_t ca = chains.chain[event.a];
        const std::uint32_t cb = chains.chain[event.b];
        if (ca != cb) {
            chain_pairs_[key_of(ca, cb)].push_back(k);
        }
    }
}

std::size_t EventLog::count_mismatches(std::span<const std::uint64_t> steps,
                                       std::span<const io::GraphSnapshot> frames) const {
    if (steps.size() != frames.size()) {
        throw std::invalid_argument("event log: as many frames as steps are needed");
    }
    ReplayGraph graph(graphs_.front());
    std::size_t next_graph = 1;
    std::size_t next_event = 0;
    std::size_t mismatches = 0;
    // A GRAPH record after p events is compared when the replay has applied exactly p events.
    const auto advance_to = [&](std::size_t position) {
        while (true) {
            while (next_graph < graphs_.size() && graph_positions_[next_graph] == next_event) {
                if (!graph.equals(graphs_[next_graph])) {
                    throw std::invalid_argument(std::format(
                        "event log: the GRAPH record after event {} differs from the replayed graph", next_event));
                }
                ++next_graph;
            }
            if (next_event >= position) {
                break;
            }
            graph.apply(events_[next_event]);
            ++next_event;
        }
    };
    for (std::size_t i = 0; i < steps.size(); ++i) {
        if (i > 0 && steps[i] <= steps[i - 1]) {
            throw std::invalid_argument("event log: frame steps must increase");
        }
        std::size_t position = next_event;
        while (position < events_.size() && events_[position].step <= steps[i]) {
            ++position;
        }
        advance_to(position);
        if (frames[i].z.size() != graph.z.size() || !graph.equals(frames[i])) {
            ++mismatches;
        }
    }
    advance_to(events_.size());
    return mismatches;
}

std::span<const std::uint32_t> EventLog::links_of(std::uint32_t a, std::uint32_t b) const noexcept {
    const auto found = pair_links_.find(key_of(a, b));
    return found == pair_links_.end() ? std::span<const std::uint32_t>{} : std::span<const std::uint32_t>(found->second);
}

std::span<const std::uint32_t> EventLog::chain_pair_events(std::uint32_t lower, std::uint32_t upper) const noexcept {
    const auto found = chain_pairs_.find(key_of(lower, upper));
    return found == chain_pairs_.end() ? std::span<const std::uint32_t>{} : std::span<const std::uint32_t>(found->second);
}

std::size_t EventLog::first_after(std::span<const std::uint32_t> indices, std::uint64_t step) const noexcept {
    const auto it = std::upper_bound(indices.begin(), indices.end(), step,
                                     [&](std::uint64_t value, std::uint32_t index) { return value < events_[index].step; });
    return static_cast<std::size_t>(it - indices.begin());
}

}  // namespace mnemo::analysis::risk

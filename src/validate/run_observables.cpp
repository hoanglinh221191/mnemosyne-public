#include "validate/run_observables.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <format>
#include <optional>
#include <stdexcept>

#include "analysis/run_reader.hpp"
#include "core/box.hpp"
#include "io/energy_codec.hpp"
#include "io/record.hpp"
#include "io/text.hpp"
#include "stickers/graph.hpp"

namespace mnemo::validate {
namespace {

using stickers::kNoMotif;
using stickers::ReactionKind;

void link_partners(std::vector<std::array<std::uint32_t, 2>>& partners, std::uint32_t a, std::uint32_t b) {
    for (const auto& [from, to] : {std::pair{a, b}, std::pair{b, a}}) {
        std::array<std::uint32_t, 2>& slots = partners[from];
        if (slots[0] == kNoMotif) {
            slots[0] = to;
        } else if (slots[1] == kNoMotif) {
            slots[1] = to;
        } else {
            throw std::runtime_error(std::format("the replayed graph gives motif {} a third partner", from));
        }
    }
}

void unlink_partners(std::vector<std::array<std::uint32_t, 2>>& partners, std::uint32_t a, std::uint32_t b) {
    for (const auto& [from, to] : {std::pair{a, b}, std::pair{b, a}}) {
        std::array<std::uint32_t, 2>& slots = partners[from];
        if (slots[0] == to) {
            slots[0] = slots[1];
            slots[1] = kNoMotif;
        } else if (slots[1] == to) {
            slots[1] = kNoMotif;
        } else {
            throw std::runtime_error(std::format("the replayed graph has no edge {}-{} to break", a, b));
        }
    }
}

std::uint32_t other_partner(const std::array<std::uint32_t, 2>& slots, std::uint32_t from) noexcept {
    return slots[0] == from ? slots[1] : slots[0];
}

}  // namespace

UnitTable integrate_events(const std::filesystem::path& events, std::uint64_t first, std::uint64_t end,
                           std::size_t blocks, StateObserver& observer) {
    if (end <= first || blocks == 0 || blocks > end - first) {
        throw std::invalid_argument("integrating a log needs a window of at least one step per block");
    }
    const std::uint64_t span = end - first;
    const auto bound = [&](std::size_t block) { return first + span * block / blocks; };
    // The block holding `step`: bound(block) <= step < bound(block + 1). The first guess can be one off,
    // since the bounds round down.
    const auto block_of = [&](std::uint64_t step) {
        auto block = static_cast<std::size_t>((step - first) * blocks / span);
        while (block + 1 < blocks && bound(block + 1) <= step) {
            ++block;
        }
        while (block > 0 && bound(block) > step) {
            --block;
        }
        return block;
    };
    std::vector<double> sums;
    std::uint64_t position = 0;
    bool started = false;
    const auto advance = [&](std::uint64_t to) {
        std::uint64_t from = std::max(position, first);
        const std::uint64_t until = std::min(to, end);
        const std::span<const double> values = observer.values();
        while (from < until) {
            const std::size_t block = block_of(from);
            const std::uint64_t block_end = std::min(until, bound(block + 1));
            const auto steps = static_cast<double>(block_end - from);
            for (std::size_t c = 0; c < values.size(); ++c) {
                sums[block * values.size() + c] += steps * values[c];
            }
            from = block_end;
        }
        position = std::max(position, to);
    };
    std::string stop_reason;
    (void)analysis::replay_events(
        events,
        [&](std::uint64_t step, const io::GraphSnapshot& graph) {
            if (!started) {
                observer.start(graph);
                sums.assign(blocks * observer.values().size(), 0.0);
                position = step;
                started = true;
            }
        },
        [&](const stickers::ReactionEvent& event) {
            advance(event.step);
            observer.apply(event);
        },
        stop_reason);
    if (!started) {
        throw std::runtime_error(std::format("{} holds no graph to start from", events.string()));
    }
    if (!stop_reason.empty()) {
        throw std::runtime_error(std::format("{} ends early: {}", events.string(), stop_reason));
    }
    advance(end);
    const std::size_t columns = observer.values().size();
    UnitTable table(columns);
    std::vector<double> row(columns);
    for (std::size_t block = 0; block < blocks; ++block) {
        const auto steps = static_cast<double>(bound(block + 1) - bound(block));
        for (std::size_t c = 0; c < columns; ++c) {
            row[c] = sums[block * columns + c] / steps;
        }
        table.add(row);
    }
    return table;
}

void PairStates::start(const io::GraphSnapshot& graph) {
    if (graph.z.size() != 2) {
        throw std::runtime_error("the pair test needs exactly two motifs");
    }
    z_ = {graph.z[0], graph.z[1]};
    bound_ = !graph.edges.empty();
    update();
}

void PairStates::apply(const stickers::ReactionEvent& event) {
    switch (event.kind) {
    case ReactionKind::kLink:
        bound_ = true;
        break;
    case ReactionKind::kUnlink:
        bound_ = false;
        break;
    case ReactionKind::kToO:
        z_[event.a] = 1;
        break;
    case ReactionKind::kToD:
        z_[event.a] = 0;
        break;
    }
    update();
}

void PairStates::update() noexcept {
    values_.fill(0.0);
    values_[static_cast<std::size_t>(z_[0] + 2 * z_[1] + (bound_ ? 4 : 0))] = 1.0;
}

LadderCounts::LadderCounts(std::size_t max_length) : max_length_(max_length), values_(2 * max_length, 0.0) {
    if (max_length < 3) {
        throw std::invalid_argument("ladder counts need a maximum length of at least 3");
    }
}

void LadderCounts::start(const io::GraphSnapshot& graph) {
    if (std::any_of(graph.z.begin(), graph.z.end(), [](std::uint8_t z) { return z == 0; })) {
        throw std::runtime_error("ladder counts need every motif O");
    }
    partners_.assign(graph.z.size(), {kNoMotif, kNoMotif});
    for (const auto& [a, b] : graph.edges) {
        link_partners(partners_, a, b);
    }
    std::fill(values_.begin(), values_.end(), 0.0);
    std::vector<std::uint8_t> counted(partners_.size(), 0);
    for (std::uint32_t m = 0; m < partners_.size(); ++m) {
        const Part part = part_of(m);
        if (counted[part.id] == 0) {
            counted[part.id] = 1;
            count(part, 1.0);
        }
    }
}

void LadderCounts::apply(const stickers::ReactionEvent& event) {
    if (event.kind == ReactionKind::kToO || event.kind == ReactionKind::kToD) {
        throw std::runtime_error("ladder counts need fixed motif states, but the log has a switch");
    }
    const Part before_a = part_of(event.a);
    const Part before_b = part_of(event.b);
    count(before_a, -1.0);
    if (before_b.id != before_a.id) {
        count(before_b, -1.0);
    }
    if (event.kind == ReactionKind::kLink) {
        link_partners(partners_, event.a, event.b);
    } else {
        unlink_partners(partners_, event.a, event.b);
    }
    const Part after_a = part_of(event.a);
    const Part after_b = part_of(event.b);
    count(after_a, 1.0);
    if (after_b.id != after_a.id) {
        count(after_b, 1.0);
    }
}

LadderCounts::Part LadderCounts::part_of(std::uint32_t motif) const noexcept {
    Part part{1, false, motif};
    for (int side = 0; side < 2; ++side) {
        std::uint32_t previous = motif;
        std::uint32_t current = partners_[motif][static_cast<std::size_t>(side)];
        while (current != kNoMotif && current != motif) {
            ++part.size;
            part.id = std::min(part.id, current);
            const std::uint32_t next = other_partner(partners_[current], previous);
            previous = current;
            current = next;
        }
        if (current == motif) {
            part.ring = true;
            return part;  // walked the whole ring on the first side
        }
    }
    return part;
}

void LadderCounts::count(const Part& part, double sign) noexcept {
    values_[part.ring ? ring_column(part.size, max_length_) : open_column(part.size, max_length_)] += sign;
}

UnitTable ladder_straightness(const std::filesystem::path& traj, std::uint64_t first, std::uint64_t end,
                              std::size_t blocks) {
    if (end <= first || blocks == 0) {
        throw std::invalid_argument("ladder straightness needs a window and blocks");
    }
    analysis::FrameStream frames(traj);
    const model::Topology& topology = frames.info().topology;
    std::vector<double> sums(blocks * 6, 0.0);
    std::vector<std::array<std::uint32_t, 2>> partners;
    while (const std::optional<io::Frame> frame = frames.next()) {
        if (frame->step < first || frame->step >= end) {
            continue;
        }
        if (!frame->has_graph) {
            throw std::runtime_error(std::format("{} has a frame without a graph", traj.string()));
        }
        const auto block = static_cast<std::size_t>((frame->step - first) * blocks / (end - first));
        const core::Box box = core::Box::orthorhombic(frame->box[0], frame->box[1], frame->box[2]);
        partners.assign(topology.motif_count(), {kNoMotif, kNoMotif});
        for (const auto& [a, b] : frame->graph.edges) {
            link_partners(partners, a, b);
        }
        const auto separation = [&](std::uint32_t from, std::uint32_t to) {
            const std::size_t i = topology.motif_sticker[from];
            const std::size_t j = topology.motif_sticker[to];
            return std::array<double, 3>{
                core::minimum_image(frame->position(0, j) - frame->position(0, i), box.lx, box.inv_lx),
                core::minimum_image(frame->position(1, j) - frame->position(1, i), box.ly, box.inv_ly),
                core::minimum_image(frame->position(2, j) - frame->position(2, i), box.lz, box.inv_lz)};
        };
        for (std::uint32_t start = 0; start < partners.size(); ++start) {
            // Walk each open ladder from its end of lower index.
            if (partners[start][0] == kNoMotif || partners[start][1] != kNoMotif) {
                continue;
            }
            std::vector<std::uint32_t> path{start};
            std::uint32_t previous = start;
            std::uint32_t current = partners[start][0];
            while (current != kNoMotif && path.size() <= 5) {
                path.push_back(current);
                const std::uint32_t next = other_partner(partners[current], previous);
                previous = current;
                current = next;
            }
            const std::size_t n = path.size();
            if ((n != 3 && n != 4) || current != kNoMotif || path.back() < start) {
                continue;
            }
            const std::size_t base = block * 6 + 3 * (n - 3);
            for (std::size_t v = 1; v + 1 < n; ++v) {
                const auto l = separation(path[v], path[v - 1]);
                const auto r = separation(path[v], path[v + 1]);
                const double s = -(l[0] * r[0] + l[1] * r[1] + l[2] * r[2]) /
                                 std::sqrt((l[0] * l[0] + l[1] * l[1] + l[2] * l[2]) *
                                           (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]));
                sums[base] += 1.0;
                sums[base + 1] += s;
                sums[base + 2] += s > 0.5 ? 1.0 : 0.0;
            }
        }
    }
    if (!frames.stop_reason().empty()) {
        throw std::runtime_error(std::format("{} ends early: {}", traj.string(), frames.stop_reason()));
    }
    UnitTable table(6);
    for (std::size_t block = 0; block < blocks; ++block) {
        table.add(std::span<const double>(sums.data() + block * 6, 6));
    }
    return table;
}

std::size_t EnergyTable::column(std::string_view name) const {
    for (std::size_t c = 0; c < names.size(); ++c) {
        if (names[c] == name) {
            return c;
        }
    }
    throw std::out_of_range(std::format("energy.mnm has no column {}", name));
}

EnergyTable read_energy(const std::filesystem::path& path) {
    io::RecordReader reader(path);
    const std::optional<io::Record> file = reader.next();
    if (!file || file->kind != io::RecordKind::kFile) {
        throw std::runtime_error(std::format("{} does not start with a FILE record", path.string()));
    }
    const std::vector<io::Column> columns = io::parse_columns(io::field_value(io::as_text(file->payload), "columns"));
    EnergyTable table;
    for (const io::Column& column : columns) {
        table.names.push_back(column.name);
    }
    while (const std::optional<io::Record> record = reader.next()) {
        if (record->kind != io::RecordKind::kEnergy) {
            continue;
        }
        const io::EnergyBlock block = io::decode_energy_block(record->payload);
        if (block.columns != columns.size()) {
            throw std::runtime_error(std::format("{} has an energy block of {} columns, not {}", path.string(),
                                                 block.columns, columns.size()));
        }
        for (std::size_t r = 0; r < block.rows; ++r) {
            std::vector<double> row(columns.size());
            for (std::size_t c = 0; c < columns.size(); ++c) {
                const std::uint64_t value = block.values[r * block.columns + c];
                row[c] = columns[c].type == io::ColumnType::kU64 ? static_cast<double>(value)
                                                                 : std::bit_cast<double>(value);
            }
            table.rows.push_back(std::move(row));
        }
    }
    if (!reader.stop_reason().empty()) {
        throw std::runtime_error(std::format("{} ends early: {}", path.string(), reader.stop_reason()));
    }
    return table;
}

}  // namespace mnemo::validate

#include "io/event_codec.hpp"

#include <format>
#include <stdexcept>

#include "io/bitpack.hpp"

namespace mnemo::io {

Bytes encode_events(std::span<const stickers::ReactionEvent> events) {
    Bytes out;
    ByteWriter writer(out);
    const std::uint64_t first_step = events.empty() ? 0 : events.front().step;
    writer.put(first_step);
    writer.put(checked_cast<std::uint32_t>(events.size(), "the event count of a block"));
    std::vector<std::uint32_t> steps;
    std::vector<std::uint32_t> kinds;
    std::vector<std::uint32_t> first;
    std::vector<std::uint32_t> second;
    steps.reserve(events.size());
    kinds.reserve(events.size());
    first.reserve(events.size());
    second.reserve(events.size());
    std::uint64_t previous = first_step;
    for (const stickers::ReactionEvent& event : events) {
        if (event.step < previous) {
            throw std::logic_error("reaction events must be stored in the order applied");
        }
        steps.push_back(checked_cast<std::uint32_t>(event.step - previous, "the step gap between two events"));
        kinds.push_back(static_cast<std::uint32_t>(event.kind));
        first.push_back(event.a);
        second.push_back(event.b == stickers::kNoMotif ? 0U : event.b + 1U);
        previous = event.step;
    }
    pack(steps, out);
    pack(kinds, out);
    pack(first, out);
    pack(second, out);
    return out;
}

std::vector<stickers::ReactionEvent> decode_events(std::span<const std::uint8_t> payload) {
    ByteReader reader(payload);
    const auto first_step = reader.get<std::uint64_t>();
    const auto count = reader.get<std::uint32_t>();
    if (count > reader.remaining() * kPackBlock) {  // each packed block takes at least one byte
        throw FormatError(std::format("an events payload of {} bytes cannot hold {} events", payload.size(), count));
    }
    std::vector<std::uint32_t> steps(count);
    std::vector<std::uint32_t> kinds(count);
    std::vector<std::uint32_t> first(count);
    std::vector<std::uint32_t> second(count);
    unpack(reader, steps);
    unpack(reader, kinds);
    unpack(reader, first);
    unpack(reader, second);
    if (reader.remaining() != 0) {
        throw FormatError(std::format("an events payload has {} bytes left over", reader.remaining()));
    }
    std::vector<stickers::ReactionEvent> events;
    events.reserve(count);
    std::uint64_t step = first_step;
    for (std::size_t k = 0; k < count; ++k) {
        if (kinds[k] > 3) {
            throw FormatError(std::format("event {} of a block has kind {}", k, kinds[k]));
        }
        const auto kind = static_cast<stickers::ReactionKind>(kinds[k]);
        const bool is_switch = kind == stickers::ReactionKind::kToO || kind == stickers::ReactionKind::kToD;
        if (is_switch != (second[k] == 0)) {
            throw FormatError(std::format("event {} of a block has a partner that does not fit its kind", k));
        }
        step += steps[k];
        events.push_back({step, first[k], second[k] == 0 ? stickers::kNoMotif : second[k] - 1U, kind});
    }
    return events;
}

}  // namespace mnemo::io

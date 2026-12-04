// O-O components, their orientation test, the windows the order-event tracker follows on them, and the endpoint
// family E(L, Dt) with its selection rule (docs/analysis.md, "O-O components and the endpoint family").
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <numbers>
#include <string>
#include <string_view>
#include <vector>

#include "analysis/components.hpp"
#include "analysis/endpoint_family.hpp"
#include "analysis/endpoint_scan.hpp"
#include "analysis/order.hpp"
#include "analysis/order_events.hpp"
#include "analysis/shuffle.hpp"
#include "app/commands.hpp"
#include "cli/options.hpp"
#include "cli/parse_arguments.hpp"
#include "io/frame_codec.hpp"
#include "io/graph_codec.hpp"
#include "model/topology.hpp"
#include "rng/pcg32.hpp"
#include "stickers/graph.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"

namespace mnemo {
namespace {

using Vec = std::array<double, 3>;
using Window = analysis::OrderEventTracker::WindowRecord;
using test::empty_frame;
using test::place;
using test::place_motif;

constexpr double kInfinity = std::numeric_limits<double>::infinity();
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

// A motif's sticker at `at` and its first and last beads 0.9 sigma either side along the unit vector t.
void place_along(io::Frame& frame, const model::Topology& topology, std::uint32_t motif, const Vec& at, const Vec& t) {
    place(frame, topology.motif_sticker[motif], at[0], at[1], at[2]);
    place(frame, topology.motif_first[motif], at[0] - 0.9 * t[0], at[1] - 0.9 * t[1], at[2] - 0.9 * t[2]);
    place(frame, topology.motif_last[motif], at[0] + 0.9 * t[0], at[1] + 0.9 * t[1], at[2] + 0.9 * t[2]);
}

Vec random_direction(rng::Pcg32& random) {
    const double cos_theta = 2.0 * random.next_unit() - 1.0;
    const double phi = 2.0 * std::numbers::pi * random.next_unit();
    const double sin_theta = std::sqrt(1.0 - cos_theta * cos_theta);
    return {sin_theta * std::cos(phi), sin_theta * std::sin(phi), cos_theta};
}

std::vector<std::size_t> sizes_of(const std::vector<analysis::OComponent>& components) {
    std::vector<std::size_t> sizes;
    for (const analysis::OComponent& component : components) {
        sizes.push_back(component.size());
    }
    return sizes;
}

// A random sticker graph on `motifs` motifs (every motif at most two partners) with about `o` of them O, and random
// positions and directions in the cube of 20 sigma of empty_frame. Rings of 3, 4, 5, ... motifs are closed first
// on the lowest motifs, `rings` of them, since random links close few; a D member opens a ring into a path.
io::Frame random_frame(const model::Topology& topology, std::uint64_t seed, double o, std::size_t rings = 0) {
    const std::size_t motifs = topology.motif_count();
    rng::Pcg32 random(seed, 31);
    stickers::StickerState state = stickers::make_sticker_state(motifs);
    std::uint32_t next = 0;
    for (std::uint32_t ring = 0; ring < rings; ++ring) {
        const std::uint32_t first = next;
        next += 3 + ring;
        for (std::uint32_t m = first; m < next; ++m) {
            state.graph.link(m, m + 1 < next ? m + 1 : first);
        }
    }
    for (std::size_t attempt = 0; attempt < 3 * motifs; ++attempt) {
        const auto a = static_cast<std::uint32_t>(random.next_unit() * static_cast<double>(motifs));
        const auto b = static_cast<std::uint32_t>(random.next_unit() * static_cast<double>(motifs));
        if (state.graph.can_link(a, b)) {
            state.graph.link(a, b);
        }
    }
    for (std::uint8_t& z : state.z) {
        z = random.next_unit() < o ? 1 : 0;
    }
    io::Frame frame = empty_frame(topology, seed);
    for (std::uint32_t m = 0; m < motifs; ++m) {
        const Vec at{1.0 + 18.0 * random.next_unit(), 1.0 + 18.0 * random.next_unit(), 1.0 + 18.0 * random.next_unit()};
        place_along(frame, topology, m, at, random_direction(random));
    }
    frame.has_graph = true;
    frame.graph = io::snapshot_of(state);
    return frame;
}

bool same_number(double a, double b) { return (std::isnan(a) && std::isnan(b)) || a == b; }

bool same_event(const analysis::OrderEvent& a, const analysis::OrderEvent& b) {
    return a.found == b.found && same_number(a.time, b.time) && a.start_step == b.start_step &&
           same_number(a.confirmed, b.confirmed) && a.start_size == b.start_size &&
           same_number(a.start_lambda, b.start_lambda) && a.frames == b.frames &&
           same_number(a.first_frame, b.first_frame) && same_number(a.last_frame, b.last_frame) && a.window == b.window;
}

std::size_t lines(const std::filesystem::path& path) {
    std::ifstream in(path);
    std::size_t count = 0;
    for (std::string line; std::getline(in, line);) {
        ++count;
    }
    return count;
}

}  // namespace

MNEMO_TEST(o_components_of_paths_rings_and_singlets) {
    // Twelve motifs, one per chain, O but 10 and 11. The O-O edges make a path 0-1-2, a ring 3-4-5-6 and a pair 8-9;
    // 7 is bonded to the D motif 10 only, and 10-11 is a D-D edge. Every direction is +z.
    const model::Topology topology = model::make_uniform_topology(12, {6, 1, 4});
    io::Frame frame = empty_frame(topology, 0);
    for (std::uint32_t m = 0; m < 12; ++m) {
        place_motif(frame, topology, m, 2.0 + 1.2 * static_cast<double>(m), 5.0);
    }
    std::vector<std::uint8_t> z(12, 1);
    z[10] = z[11] = 0;
    frame.has_graph = true;
    frame.graph = io::GraphSnapshot{z, {{0, 1}, {1, 2}, {3, 4}, {3, 6}, {4, 5}, {5, 6}, {7, 10}, {8, 9}, {10, 11}}};
    {
        const analysis::OComponents found(topology, frame, 20, 7);
        const std::vector<analysis::OComponent>& list = found.components();
        CHECK(found.o_motifs() == 10);
        CHECK(sizes_of(list) == (std::vector<std::size_t>{4, 3, 2, 1}));
        CHECK(list[0].members == (std::vector<std::uint32_t>{3, 4, 5, 6}) && list[0].ring() && list[0].edges == 4);
        CHECK(list[1].members == (std::vector<std::uint32_t>{0, 1, 2}) && !list[1].ring() && list[1].edges == 2);
        CHECK(list[2].members == (std::vector<std::uint32_t>{8, 9}) && !list[2].ring() && list[2].edges == 1);
        CHECK(list[3].members == std::vector<std::uint32_t>{7} && list[3].edges == 0 && !list[3].ring());
        CHECK(list[0].chains == 4 && list[3].chains == 1);
        // Pbar2 is 1, and every shuffle deals +z back: the null equals it and the strict test fails.
        CHECK(list[0].pbar2 == 1.0 && list[1].pbar2 == 1.0 && list[0].null_max == 1.0 && !list[0].oriented());
        CHECK(std::isnan(list[3].pbar2) && std::isnan(list[3].null_max) && !list[3].oriented());
    }
    // Motif 1 along x: both edges of the path are perpendicular, P2 = -1/2.
    place_along(frame, topology, 1, {3.2, 5.0, 0.0}, {1.0, 0.0, 0.0});
    CHECK_NEAR(analysis::OComponents(topology, frame, 20, 7).components()[1].pbar2, -0.5, 1e-15);
    // Without shuffles there is no null, and nothing passes.
    {
        const analysis::OComponents found(topology, frame, 0, 7);
        CHECK(std::isnan(found.components()[0].null_max) && !found.components()[0].oriented());
        CHECK(found.components()[0].pbar2 == 1.0);
    }
    // Motif 9 turned D: 8 is a component of one.
    frame.graph.z[9] = 0;
    CHECK(sizes_of(analysis::OComponents(topology, frame, 20, 7).components()) ==
          (std::vector<std::size_t>{4, 3, 1, 1}));
    // No graph: no O motif. A motif with a third partner, or a graph of another size, is refused.
    frame.has_graph = false;
    CHECK(analysis::OComponents(topology, frame, 20, 7).components().empty());
    frame.has_graph = true;
    frame.graph = io::GraphSnapshot{std::vector<std::uint8_t>(12, 1), {{0, 1}, {0, 2}, {0, 3}}};
    CHECK_THROWS(analysis::OComponents(topology, frame, 20, 7), std::invalid_argument);
    frame.graph = io::GraphSnapshot{std::vector<std::uint8_t>(11, 1), {}};
    CHECK_THROWS(analysis::OComponents(topology, frame, 20, 7), std::invalid_argument);
}

MNEMO_TEST(o_components_are_the_ladders_of_order_of_frame) {
    // Random valence-2 graphs with random O states: the components by size, rings apart, must be the open ladders
    // and rings that order_of_frame walks (ladder_lengths.csv of -analyze).
    const model::Topology topology = model::make_uniform_topology(300, {6, 1, 4});
    std::size_t rings = 0;
    std::size_t longest = 0;
    for (std::uint64_t seed = 1; seed <= 6; ++seed) {
        const io::Frame frame = random_frame(topology, seed, 0.85, 10);
        const analysis::OComponents found(topology, frame, 0, 0);
        analysis::IsotropicBaseline baseline;
        analysis::LadderLengths lengths;
        (void)analysis::order_of_frame(topology, frame, 2.0, baseline, &lengths);
        std::vector<std::size_t> open_counts(std::max(lengths.open.size(), lengths.rings.size()) + 1, 0);
        std::vector<std::size_t> ring_counts(open_counts.size(), 0);
        bool fits = true;
        for (const analysis::OComponent& component : found.components()) {
            if (component.size() >= open_counts.size()) {
                fits = false;
                break;
            }
            ++(component.ring() ? ring_counts : open_counts)[component.size()];
            rings += component.ring() ? 1 : 0;
            longest = std::max(longest, component.size());
        }
        CHECK(fits);
        lengths.open.resize(open_counts.size(), 0);
        lengths.rings.resize(ring_counts.size(), 0);
        CHECK(open_counts == lengths.open && ring_counts == lengths.rings);
    }
    test::note(std::format("6 random graphs of 300 motifs: {} rings, the longest component {}", rings, longest));
    CHECK(rings >= 6 && longest >= 10);
}

MNEMO_TEST(pbar2_null_deals_the_frame_directions) {
    // The null of every component is the largest Pbar2 of its edges over deal(dealt, seed, k) for k < 20, the O
    // directions of the frame in motif order: written here apart from OComponents, summed in the same order. Once
    // with random directions, once with the members of the two largest components turned to +z.
    const model::Topology topology = model::make_uniform_topology(80, {6, 1, 4});
    io::Frame frame = random_frame(topology, 9, 0.75, 3);
    std::vector<std::uint32_t> dealt;
    const auto check = [&](std::size_t& checked, std::size_t& oriented) {
        const analysis::OComponents found(topology, frame, 20, 99);
        std::vector<std::uint32_t> index(80, 0);
        std::vector<Vec> t;
        for (std::uint32_t m = 0; m < 80; ++m) {
            if (frame.graph.z[m] == 0) {
                continue;
            }
            index[m] = static_cast<std::uint32_t>(t.size());
            const Vec a{frame.position(0, topology.motif_first[m]), frame.position(1, topology.motif_first[m]),
                        frame.position(2, topology.motif_first[m])};
            const Vec b{frame.position(0, topology.motif_last[m]), frame.position(1, topology.motif_last[m]),
                        frame.position(2, topology.motif_last[m])};
            const Vec d{b[0] - a[0], b[1] - a[1], b[2] - a[2]};
            const double length = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
            t.push_back({d[0] / length, d[1] / length, d[2] / length});
        }
        const auto mean_p2 = [&](const analysis::OComponent& component) {
            double sum = 0.0;
            for (const auto& [a, b] : frame.graph.edges) {
                if (frame.graph.z[a] != 0 && frame.graph.z[b] != 0 &&
                    std::binary_search(component.members.begin(), component.members.end(), a)) {
                    const Vec& u = t[dealt[index[a]]];
                    const Vec& v = t[dealt[index[b]]];
                    const double c = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
                    sum += 1.5 * c * c - 0.5;
                }
            }
            return sum / static_cast<double>(component.edges);
        };
        dealt.resize(t.size());
        bool same = true;
        for (const analysis::OComponent& component : found.components()) {
            if (component.edges == 0) {
                continue;
            }
            for (std::uint32_t i = 0; i < dealt.size(); ++i) {
                dealt[i] = i;
            }
            double null = -kInfinity;
            const double observed = mean_p2(component);
            for (std::uint64_t k = 0; k < 20; ++k) {
                analysis::deal(dealt, 99, k);
                null = std::max(null, mean_p2(component));
            }
            same = same && observed == component.pbar2 && null == component.null_max &&
                   component.oriented() == (observed > null);
            ++checked;
            oriented += component.oriented() ? 1 : 0;
        }
        return std::pair{same, found.components()};
    };
    std::size_t checked = 0;
    std::size_t oriented = 0;
    const auto [random_same, components] = check(checked, oriented);
    CHECK(random_same);
    test::note(std::format("random directions: {} components with an edge, {} of them above their null", checked,
                           oriented));
    CHECK(checked >= 5);
    // The largest along +z: a shuffle gives it back Pbar2 = 1 only by dealing all its own directions back to it.
    for (const std::uint32_t m : components[0].members) {
        place_motif(frame, topology, m, frame.position(0, topology.motif_sticker[m]),
                    frame.position(1, topology.motif_sticker[m]));
    }
    checked = 0;
    oriented = 0;
    const auto [aligned_same, aligned] = check(checked, oriented);
    CHECK(aligned_same && aligned[0].pbar2 == 1.0 && aligned[0].oriented() && aligned[0].null_max < 1.0);
    test::note(std::format("the largest component, {} motifs, along +z: Pbar2 1, null {:.3f}; {} of {} above their "
                           "null", aligned[0].size(), aligned[0].null_max, oriented, checked));
    // A deal is a permutation, and the same one for the same seed and shuffle.
    std::vector<std::uint32_t> again(dealt.size());
    analysis::deal(again, 99, 19);
    CHECK(again == dealt);
    std::sort(again.begin(), again.end());
    bool permutation = true;
    for (std::uint32_t i = 0; i < again.size(); ++i) {
        permutation = permutation && again[i] == i;
    }
    CHECK(permutation);
}

MNEMO_TEST(component_windows_grow_shrink_break_and_merge) {
    // Objects of 4 or more followed without a limit, frames 10 tau0 apart.
    analysis::OrderEventTracker tracker({4, 0.0, kInfinity}, 0.0);
    std::vector<double> times;
    const auto add = [&](std::size_t k, const std::vector<std::vector<std::uint32_t>>& objects) {
        std::vector<analysis::TrackedObject> tracked;
        for (const std::vector<std::uint32_t>& members : objects) {
            tracked.push_back({&members, static_cast<double>(members.size())});
        }
        tracker.add_objects(1000 * k, 10.0 * static_cast<double>(k), tracked);
        times.push_back(10.0 * static_cast<double>(k));
        std::vector<std::size_t> ids;
        for (const analysis::OrderEventTracker::Owner& owner : tracker.owners()) {
            ids.push_back(owner.window);
        }
        return ids;
    };
    using Ids = std::vector<std::size_t>;
    const std::vector<std::uint32_t> first{0, 1, 2, 3};
    const std::vector<std::uint32_t> grown{0, 1, 2, 3, 4, 5};
    const std::vector<std::uint32_t> shrunk{2, 3, 4, 5};        // keeps 4 of 6
    const std::vector<std::uint32_t> whole{2, 3, 4, 5, 6, 7, 8, 9};
    const std::vector<std::uint32_t> left{2, 3, 4, 5};
    const std::vector<std::uint32_t> right{6, 7, 8, 9};
    const std::vector<std::uint32_t> other{2, 3, 10, 11, 12, 13, 14};  // keeps 2 of 8
    CHECK(add(0, {first}) == Ids{0} && tracker.opened() == 1);
    CHECK(add(1, {grown}) == Ids{0});
    CHECK(add(2, {shrunk}) == Ids{0});
    CHECK(add(3, {whole}) == Ids{0});
    // A break into halves: the window keeps exactly half in each and goes on with the one listed first; the other
    // half opens window 1.
    CHECK(add(4, {left, right}) == (Ids{0, 1}) && tracker.opened() == 2 && tracker.owners()[1].start == 40.0);
    // The halves merge again: both windows go on with it, so the younger one is dropped.
    CHECK(add(5, {whole}) == Ids{0} && tracker.owners()[0].start == 0.0);
    // Less than half kept: window 0 ends at 50 and window 2 opens.
    CHECK(add(6, {other}) == Ids{2});
    CHECK(add(7, {}).empty());
    const std::vector<Window> windows = tracker.windows();
    CHECK(windows.size() == 2);
    CHECK(windows[0].id == 0 && windows[0].start == 0.0 && windows[0].last == 50.0 && !windows[0].open &&
          windows[0].start_size == 4);
    CHECK(windows[1].id == 2 && windows[1].start == 60.0 && windows[1].last == 60.0 && windows[1].start_lambda == 7.0);
    // The events read off them: lasting 30, window 0 from 0, confirmed at 30; lasting 60, none, censored at 70 - 60.
    const analysis::OrderEvent held = analysis::event_of_windows(windows, times, 30.0);
    CHECK(held.found && held.time == 0.0 && held.confirmed == 30.0 && held.window == 0 && held.start_step == 0);
    const analysis::OrderEvent none = analysis::event_of_windows(windows, times, 60.0);
    CHECK(!none.found && none.time == 10.0 && none.frames == 8 && none.last_frame == 70.0);
    CHECK(analysis::event_of_windows(windows, times, 0.0).window == 0);
    CHECK(std::isnan(analysis::event_of_windows(windows, {}, 0.0).time));
}

MNEMO_TEST(family_events_are_those_of_trackers_with_each_persist) {
    // Random histories of three components that drift, grow, shrink, merge and vanish, 120 frames 10 tau0 apart with
    // the quench at 25. The event read off the windows of one tracker without a limit must be, field by field, the
    // one that a tracker with each Delta t_persist finds.
    const std::vector<double> persists{0.0, 10.0, 20.0, 35.0, 50.0, 100.0, 1e9};
    std::size_t found = 0;
    std::size_t compared = 0;
    bool same = true;
    for (std::uint64_t seed = 0; seed < 200; ++seed) {
        rng::Pcg32 random(seed, 41);
        analysis::OrderEventTracker unlimited({4, 0.0, kInfinity}, 25.0);
        std::vector<analysis::OrderEventTracker> limited;
        for (const double persist : persists) {
            limited.emplace_back(analysis::OrderThresholds{4, 0.0, persist}, 25.0);
        }
        std::array<std::uint32_t, 3> offset{0, 0, 0};
        std::array<std::uint32_t, 3> length{6, 6, 6};
        std::vector<double> times;
        for (std::uint64_t k = 0; k < 120; ++k) {
            std::vector<std::vector<std::uint32_t>> objects;
            for (std::size_t c = 0; c < 3; ++c) {
                offset[c] = std::min<std::uint32_t>(20, offset[c] + static_cast<std::uint32_t>(3.0 * random.next_unit()));
                offset[c] -= offset[c] > 0 && random.next_unit() < 0.4 ? 1 : 0;
                length[c] = std::clamp<std::uint32_t>(length[c] + static_cast<std::uint32_t>(3.0 * random.next_unit()),
                                                      2, 21) - 1;
                if (random.next_unit() < 0.8) {
                    std::vector<std::uint32_t> members;
                    for (std::uint32_t i = 0; i < length[c]; ++i) {
                        members.push_back(100 * static_cast<std::uint32_t>(c) + offset[c] + i);
                    }
                    objects.push_back(members);
                }
            }
            if (objects.size() >= 2 && random.next_unit() < 0.15) {  // the first two merge
                objects[0].insert(objects[0].end(), objects[1].begin(), objects[1].end());
                objects.erase(objects.begin() + 1);
            }
            std::stable_sort(objects.begin(), objects.end(),
                             [](const auto& a, const auto& b) { return a.size() > b.size(); });
            std::vector<analysis::TrackedObject> tracked;
            for (const std::vector<std::uint32_t>& members : objects) {
                if (members.size() >= 4) {
                    tracked.push_back({&members, 0.5 + static_cast<double>(members.size())});
                }
            }
            const double time = 10.0 * static_cast<double>(k);
            unlimited.add_objects(1000 * k, time, tracked);
            for (analysis::OrderEventTracker& tracker : limited) {
                tracker.add_objects(1000 * k, time, tracked);
            }
            if (time >= 25.0) {
                times.push_back(time - 25.0);
            }
        }
        const std::vector<Window> windows = unlimited.windows();
        for (std::size_t p = 0; p < persists.size(); ++p) {
            const analysis::OrderEvent expected = limited[p].result();
            const analysis::OrderEvent derived = analysis::event_of_windows(windows, times, persists[p]);
            same = same && same_event(expected, derived);
            found += expected.found ? 1 : 0;
            ++compared;
        }
    }
    test::note(std::format("{} events in {} comparisons", found, compared));
    CHECK(same);
    CHECK(found > compared / 4 && found < compared);
}

MNEMO_TEST(endpoint_outcomes_censor_birth_and_commitment) {
    // A run of 11 frames 10 tau0 apart with one window at L = 4 from 20 to 60, born at 10.
    analysis::FamilyRun run;
    for (std::size_t k = 0; k <= 10; ++k) {
        run.times.push_back(10.0 * static_cast<double>(k));
    }
    run.largest = {3, 3, 5, 6, 6, 5, 4, 3, 1, 2, 3};
    run.s.assign(11, 0.1);
    run.windows = {{Window{2000, 20.0, 60.0, 5, 0.8, false, 0}}};
    run.births = {{10.0}};
    analysis::FamilyRule rule;
    rule.follow_up = 20.0;
    const analysis::EndpointOutcome held = analysis::endpoint_outcome(run, 0, 4, 30.0, rule);
    CHECK(held.event.found && held.event.time == 20.0 && held.event.confirmed == 50.0 && held.event.window == 0);
    CHECK(held.birth == 10.0 && held.follow_up == 50.0 && held.followed);
    CHECK(held.fall == 80.0);   // the first frame after 50 with the largest component below 4 / 2
    CHECK(!held.double_found);  // the window lasted 40, not 60
    const analysis::EndpointOutcome quick = analysis::endpoint_outcome(run, 0, 4, 20.0, rule);
    CHECK(quick.event.confirmed == 40.0 && quick.double_found && quick.double_window == 0 && quick.fall == 80.0);
    // At L = 2 nothing falls below 1.
    CHECK(std::isnan(analysis::endpoint_outcome(run, 0, 2, 30.0, rule).fall));
    // Lasting 50: none, censored at 100 - 50. Lasting 200: longer than the run, no use.
    const analysis::EndpointOutcome none = analysis::endpoint_outcome(run, 0, 4, 50.0, rule);
    CHECK(!none.event.found && none.event.time == 50.0 && analysis::usable(none.event) && std::isnan(none.birth));
    CHECK(!analysis::usable(analysis::endpoint_outcome(run, 0, 4, 200.0, rule).event));
    // A follow-up of 50 tau0 is short of the rule's 5000.
    CHECK(!analysis::endpoint_outcome(run, 0, 4, 30.0, analysis::FamilyRule{}).followed);
    CHECK_THROWS((void)analysis::endpoint_outcome(run, 1, 8, 30.0, rule), std::invalid_argument);
}

MNEMO_TEST(s_bar_groups_and_the_selection_rule) {
    // s over 10 frames 100 tau0 apart: a window of 500 tau0 is 5 frames.
    std::vector<double> times;
    for (std::size_t k = 0; k < 10; ++k) {
        times.push_back(100.0 * static_cast<double>(k));
    }
    const std::vector<double> s{0.0, 0.0, 0.0, 0.0, 0.0, 0.1, 0.2, 0.3, 0.4, 0.5};
    const analysis::SBar bar = analysis::s_bar(times, s, 500.0);
    CHECK(bar.frames == 5);
    CHECK_NEAR(bar.max, 0.3, 1e-15);
    CHECK_NEAR(bar.last, 0.3, 1e-15);
    CHECK_NEAR(analysis::s_bar(times, std::vector<double>{0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, 0.0, 0.0}, 500.0).max,
               0.1, 1e-15);
    CHECK(std::isnan(analysis::s_bar(std::vector<double>{0.0, 100.0}, std::vector<double>{0.0, 0.0}, 500.0).max));
    std::vector<double> uneven = times;
    uneven[3] = 310.0;
    CHECK_THROWS((void)analysis::s_bar(uneven, s, 500.0), std::invalid_argument);
    CHECK_THROWS((void)analysis::s_bar(times, std::vector<double>{0.0}, 500.0), std::invalid_argument);

    // Groups at s_iso 0.02.
    const analysis::FamilyRule rule;
    const auto group = [&rule](double max, double last) {
        analysis::SBar sbar;
        sbar.frames = 50;
        sbar.max = max;
        sbar.last = last;
        return analysis::classify(false, sbar, 0.02, rule);
    };
    CHECK(group(0.04, 0.03) == analysis::RunGroup::kNegative2);
    CHECK(group(0.041, 0.03) == analysis::RunGroup::kUnclassified);
    CHECK(group(0.071, 0.041) == analysis::RunGroup::kPositive);
    CHECK(group(0.071, 0.04) == analysis::RunGroup::kUnclassified);  // fell back to s_iso + 0.02
    CHECK(group(0.069, 0.06) == analysis::RunGroup::kUnclassified);  // never s_iso + 0.05
    CHECK(group(kNan, kNan) == analysis::RunGroup::kUnclassified);
    CHECK(analysis::classify(true, bar, 0.02, rule) == analysis::RunGroup::kNegative1);
    CHECK(analysis::group_name(analysis::RunGroup::kPositive) == "pos");
    CHECK_NEAR(analysis::isolated_fraction(0.0, 3.6), 0.0266, 5e-5);
    CHECK_NEAR(analysis::isolated_fraction(0.5, 3.6), 0.0163, 5e-5);

    // Four runs (neg1, neg2, pos, pos) under four endpoints, L 4 and 8 by Dt 0 and 10.
    const auto outcome = [](bool found, bool fell) {
        analysis::EndpointOutcome o;
        o.event.frames = 10;
        o.event.last_frame = 100.0;
        o.event.found = found;
        o.event.time = found ? 10.0 : 50.0;
        o.event.window = 0;
        o.followed = found;
        o.fall = fell ? 60.0 : kNan;
        o.double_found = found;
        o.double_window = 0;
        return o;
    };
    const std::vector<std::vector<analysis::EndpointOutcome>> outcomes{
        {outcome(true, false), outcome(false, false), outcome(false, false), outcome(false, false)},
        {outcome(false, false), outcome(false, false), outcome(false, false), outcome(false, false)},
        {outcome(true, false), outcome(true, false), outcome(true, false), outcome(true, false)},
        {outcome(true, false), outcome(true, true), outcome(true, false), outcome(true, false)}};
    const std::vector<analysis::RunGroup> groups{analysis::RunGroup::kNegative1, analysis::RunGroup::kNegative2,
                                                 analysis::RunGroup::kPositive, analysis::RunGroup::kPositive};
    const std::vector<std::size_t> sizes{4, 8};
    const std::vector<double> persists{0.0, 10.0};
    const std::vector<analysis::EndpointRow> rows = analysis::family_table(outcomes, groups, sizes, persists, rule);
    CHECK(rows.size() == 4 && rows[1].size == 4 && rows[1].persist == 10.0 && rows[2].size == 8);
    CHECK(!rows[0].background && rows[0].specificity && rows[0].sensitivity && rows[0].commitment);
    CHECK(rows[1].background && rows[1].followed == 2 && rows[1].fell == 1 && !rows[1].commitment);
    CHECK(rows[2].meets() && rows[3].meets() && rows[2].model_events == 2 && rows[2].same_window == 2);
    CHECK(rows[2].groups[2].runs == 2 && rows[2].groups[2].events == 2 && rows[2].groups[0].events == 0);
    CHECK(analysis::chosen_endpoint(rows) == 2);
    CHECK(analysis::chosen_endpoint(std::vector<analysis::EndpointRow>(rows.begin(), rows.begin() + 2)) ==
          static_cast<std::size_t>(-1));

    // Specificity at the bound: 1 event in 20 runs of Neg2 is 5 %, 2 are too many. Without a Neg2 run it is not met.
    for (const std::size_t events : {1U, 2U}) {
        std::vector<std::vector<analysis::EndpointOutcome>> many{{outcome(false, false)}, {outcome(true, false)}};
        std::vector<analysis::RunGroup> kinds{analysis::RunGroup::kNegative1, analysis::RunGroup::kPositive};
        for (std::size_t r = 0; r < 20; ++r) {
            many.push_back({outcome(r < events, false)});
            kinds.push_back(analysis::RunGroup::kNegative2);
        }
        const std::vector<analysis::EndpointRow> one =
            analysis::family_table(many, kinds, std::vector<std::size_t>{4}, std::vector<double>{0.0}, rule);
        CHECK(one[0].specificity == (events == 1));
    }
    const std::vector<analysis::EndpointRow> lone =
        analysis::family_table(std::vector<std::vector<analysis::EndpointOutcome>>{{outcome(false, false)}},
                               std::vector<analysis::RunGroup>{analysis::RunGroup::kNegative1},
                               std::vector<std::size_t>{4}, std::vector<double>{0.0}, rule);
    CHECK(lone[0].background && !lone[0].specificity && !lone[0].sensitivity && !lone[0].commitment);
}

MNEMO_TEST(endpoint_scan_follows_a_growing_ladder) {
    // 40 motifs: 0-19 form a ladder along +z, 0-1-2-..., one motif longer every frame from 2 motifs at frame 0;
    // 20-39 are O singlets with random directions, which put the null of the ladder below its Pbar2 of 1. The window
    // at L = 4 opens at frame 2 (20 tau0) and is born at frame 1, when the ladder reached 3; at L = 8, frame 6.
    const model::Topology topology = model::make_uniform_topology(40, {6, 1, 4});
    analysis::EndpointScan scan(std::vector<std::size_t>{4, 8}, 20, 0.0);
    analysis::EndpointScan late(std::vector<std::size_t>{4}, 20, 30.0);
    rng::Pcg32 random(3, 5);
    std::vector<Vec> background(20);
    for (Vec& t : background) {
        t = random_direction(random);
    }
    bool rows = true;
    std::size_t skipped = 0;
    for (std::uint64_t k = 0; k < 12; ++k) {
        io::Frame frame = empty_frame(topology, 2000 * k);  // time 10 k
        frame.has_graph = true;
        frame.graph.z.assign(40, 0);
        const std::uint32_t n = std::min<std::uint32_t>(2 + static_cast<std::uint32_t>(k), 20);
        for (std::uint32_t m = 0; m < n; ++m) {
            frame.graph.z[m] = 1;
            place_motif(frame, topology, m, 1.0 + 0.9 * static_cast<double>(m), 5.0);
            if (m + 1 < n) {
                frame.graph.edges.push_back({m, m + 1});
            }
        }
        for (std::uint32_t i = 0; i < 20; ++i) {
            frame.graph.z[20 + i] = 1;
            place_along(frame, topology, 20 + i, {2.0 + 0.8 * static_cast<double>(i), 12.0, 10.0}, background[i]);
        }
        const std::optional<analysis::ComponentFrame> row = scan.add(topology, frame);
        // From 4 motifs on, a shuffle gives the ladder its own Pbar2 only by dealing all its +z back to it.
        rows = rows && row && row->largest == n && row->o_motifs == n + 20 && row->time == 10.0 * static_cast<double>(k) &&
               row->multiple == 1 && row->in_three == (n >= 3 ? n : 0) && !row->largest_ring &&
               row->largest_pbar2 == 1.0 && (n < 4 || row->oriented_largest == n);
        skipped += late.add(topology, frame) ? 0 : 1;
    }
    CHECK(rows);
    CHECK(skipped == 3);  // frames at 0, 10 and 20 come before the quench at 30
    const analysis::FamilyRun run = scan.run(false, 0.01);
    CHECK(!run.control && run.s_iso == 0.01 && run.times.size() == 12 && run.largest.front() == 2 &&
          run.largest.back() == 13);
    CHECK_NEAR(run.s.back(), 33.0 / 40.0, 1e-15);
    CHECK(run.windows.size() == 2 && run.births.size() == 2);
    CHECK(run.windows[0].size() == 1 && run.windows[0][0].start == 20.0 && run.windows[0][0].open &&
          run.windows[0][0].start_size == 4 && run.windows[0][0].last == 110.0);
    CHECK(run.births[0] == std::vector<double>{10.0});
    CHECK(run.windows[1].size() == 1 && run.windows[1][0].start == 60.0 && run.births[1] == std::vector<double>{10.0});
    // The sizes must be ascending and at least 3, and the null needs a shuffle.
    CHECK_THROWS(analysis::EndpointScan(std::vector<std::size_t>{2}, 20, 0.0), std::invalid_argument);
    CHECK_THROWS(analysis::EndpointScan(std::vector<std::size_t>{8, 4}, 20, 0.0), std::invalid_argument);
    CHECK_THROWS(analysis::EndpointScan(std::vector<std::size_t>{4}, 0, 0.0), std::invalid_argument);
}

MNEMO_TEST(order_endpoints_command_and_component_objects) {
    // Three model runs and two control runs, short sticker runs; then -order-endpoints over them, and -order-survival
    // and -analyze with -order-object component.
    const test::TempDir dir("order_endpoints");
    for (std::uint64_t seed = 1; seed <= 5; ++seed) {
        cli::Options run;
        run.command = cli::Command::kRun;
        run.seed = seed;
        run.system.chains = 16;
        run.stickers.bond_rate = 20.0;
        run.stickers.switch_rate = 2.0;
        run.stickers.dg0 = -1.0;  // O favoured
        run.steps = 400;
        run.thermo_every = 100;
        run.traj_every = 50;
        run.out_dir = (dir.path() / "runs" / (seed <= 3 ? "model" : "control") / std::format("r{}", seed)).string();
        run.quiet = true;
        CHECK(app::run_md(run) == 0);
    }
    cli::Options endpoints;
    endpoints.command = cli::Command::kOrderEndpoints;
    endpoints.order_runs = (dir.path() / "runs" / "model").string();
    endpoints.order_negatives = (dir.path() / "runs" / "control").string();
    endpoints.order_bend_cost = 3.6;
    endpoints.threads = 2;
    endpoints.out_dir = (dir.path() / "endpoints").string();
    endpoints.quiet = true;
    cli::validate(endpoints);
    CHECK(app::run_order_endpoints(endpoints) == 0);
    CHECK(lines(dir.path() / "endpoints" / "endpoint_runs.csv") == 1 + 5);
    CHECK(lines(dir.path() / "endpoints" / "endpoint_events.csv") == 1 + 5 * 25);
    CHECK(lines(dir.path() / "endpoints" / "endpoint_family.csv") == 1 + 25);
    CHECK(lines(dir.path() / "endpoints" / "largest_components.csv") == 1 + 5 * 9);  // frames 0, 50, ..., 400
    // A run listed twice is refused.
    endpoints.order_negatives = endpoints.order_runs;
    CHECK_THROWS(app::run_order_endpoints(endpoints), std::runtime_error);

    cli::Options survival;
    survival.command = cli::Command::kOrderSurvival;
    survival.order_runs = (dir.path() / "runs" / "model").string();
    survival.order_object = cli::OrderObject::kComponent;
    survival.order_size = 2;
    survival.order_persist = 0.5;
    survival.out_dir = (dir.path() / "survival").string();
    survival.quiet = true;
    cli::validate(survival);
    CHECK(app::run_order_survival(survival) == 0);
    CHECK(lines(dir.path() / "survival" / "order_events.csv") == 1 + 3);
    {
        std::ifstream in(dir.path() / "survival" / "order_summary.csv");
        std::string header;
        std::string row;
        std::getline(in, header);
        std::getline(in, row);
        CHECK(header.starts_with("runs,used,events,censored,object,shuffles,size,persist,"));
        CHECK(row.find(",component,20,2,0.5,") != std::string::npos);
    }

    cli::Options analyze;
    analyze.command = cli::Command::kAnalyze;
    analyze.analyze_dir = (dir.path() / "runs" / "model" / "r1").string();
    analyze.order_object = cli::OrderObject::kComponent;
    analyze.out_dir = (dir.path() / "analysis").string();
    analyze.quiet = true;
    CHECK(app::run_analyze(analyze) == 0);
    CHECK(lines(dir.path() / "analysis" / "components.csv") == 1 + 9);
    CHECK(std::filesystem::exists(dir.path() / "analysis" / "component_list.csv"));
    CHECK(std::filesystem::exists(dir.path() / "analysis" / "clusters.csv"));
    CHECK(!std::filesystem::exists(dir.path() / "analysis" / "order_event.csv"));
    analyze.order_size = 2;
    analyze.order_persist = 0.5;
    CHECK(app::run_analyze(analyze) == 0);
    CHECK(lines(dir.path() / "analysis" / "order_event.csv") == 1 + 1);

    // The options: -order-object parses; -order-q, -order-thresholds and a missing -order-negatives or
    // -order-bend-cost are refused with it or with -order-endpoints.
    cli::Options parsed;
    const std::vector<std::string_view> arguments{"-order-object", "component", "-order-bend-cost", "3.6"};
    cli::apply_command_line(arguments, parsed);
    CHECK(parsed.order_object == cli::OrderObject::kComponent && parsed.order_bend_cost == 3.6);
    const std::vector<std::string_view> wrong{"-order-object", "ladder"};
    CHECK_THROWS(cli::apply_command_line(wrong, parsed), std::invalid_argument);
    cli::Options bad;
    bad.order_object = cli::OrderObject::kComponent;
    bad.order_q = 0.5;
    CHECK_THROWS(cli::validate(bad), std::invalid_argument);
    bad.order_q = 0.0;
    bad.order_shuffles = 0;
    CHECK_THROWS(cli::validate(bad), std::invalid_argument);
    bad.order_shuffles = 20;
    bad.command = cli::Command::kOrderThresholds;
    bad.order_runs = "runs";
    CHECK_THROWS(cli::validate(bad), std::invalid_argument);
    cli::Options family;
    family.command = cli::Command::kOrderEndpoints;
    family.order_runs = "runs";
    family.order_bend_cost = 3.6;
    CHECK_THROWS(cli::validate(family), std::invalid_argument);
    family.order_negatives = "controls";
    family.order_bend_cost = kNan;
    CHECK_THROWS(cli::validate(family), std::invalid_argument);
}

}  // namespace mnemo

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <numbers>
#include <numeric>
#include <string>
#include <tuple>
#include <vector>

#include "analysis/clusters.hpp"
#include "analysis/order.hpp"
#include "analysis/order_events.hpp"
#include "analysis/order_thresholds.hpp"
#include "analysis/survival.hpp"
#include "app/commands.hpp"
#include "cli/options.hpp"
#include "cli/parse_arguments.hpp"
#include "core/box.hpp"
#include "io/frame_codec.hpp"
#include "model/topology.hpp"
#include "rng/pcg32.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"

namespace mnemo {
namespace {

using Vec = std::array<double, 3>;
using test::empty_frame;
using test::place;
using test::place_motif;

// A motif's sticker at (x, y, z) and its first and last beads 0.9 sigma either side along the unit vector t.
void place_along(io::Frame& frame, const model::Topology& topology, std::uint32_t motif, const Vec& at, const Vec& t) {
    place(frame, topology.motif_sticker[motif], at[0], at[1], at[2]);
    place(frame, topology.motif_first[motif], at[0] - 0.9 * t[0], at[1] - 0.9 * t[1], at[2] - 0.9 * t[2]);
    place(frame, topology.motif_last[motif], at[0] + 0.9 * t[0], at[1] + 0.9 * t[1], at[2] + 0.9 * t[2]);
}

std::vector<std::size_t> sizes_of(const std::vector<analysis::AlignedCluster>& clusters) {
    std::vector<std::size_t> sizes;
    for (const analysis::AlignedCluster& cluster : clusters) {
        sizes.push_back(cluster.size());
    }
    return sizes;
}

// The clusters by a direct search over every pair of O motifs, written apart from AlignedClusters: largest first,
// ties by first member, as it lists them.
std::vector<std::vector<std::uint32_t>> direct_clusters(const model::Topology& topology, const io::Frame& frame,
                                                       double contact, double angle) {
    const core::Box box = core::Box::orthorhombic(frame.box[0], frame.box[1], frame.box[2]);
    const auto position = [&](std::size_t bead) {
        return Vec{frame.position(0, bead), frame.position(1, bead), frame.position(2, bead)};
    };
    std::vector<std::uint32_t> o;
    std::vector<Vec> t;
    for (std::uint32_t m = 0; m < topology.motif_count(); ++m) {
        if (frame.graph.z[m] != 0) {
            o.push_back(m);
            const Vec a = position(topology.motif_first[m]);
            const Vec b = position(topology.motif_last[m]);
            const double length = std::hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
            t.push_back({(b[0] - a[0]) / length, (b[1] - a[1]) / length, (b[2] - a[2]) / length});
        }
    }
    std::vector<std::size_t> component(o.size());
    std::iota(component.begin(), component.end(), std::size_t{0});
    const auto relabel = [&](std::size_t from, std::size_t to) {
        for (std::size_t& c : component) {
            c = c == from ? to : c;
        }
    };
    for (std::size_t i = 0; i < o.size(); ++i) {
        for (std::size_t j = i + 1; j < o.size(); ++j) {
            const Vec a = position(topology.motif_sticker[o[i]]);
            const Vec b = position(topology.motif_sticker[o[j]]);
            const double dx = core::minimum_image(b[0] - a[0], box.lx, box.inv_lx);
            const double dy = core::minimum_image(b[1] - a[1], box.ly, box.inv_ly);
            const double dz = core::minimum_image(b[2] - a[2], box.lz, box.inv_lz);
            const double cosine = std::abs(t[i][0] * t[j][0] + t[i][1] * t[j][1] + t[i][2] * t[j][2]);
            if (dx * dx + dy * dy + dz * dz < contact * contact && cosine >= std::cos(angle * std::numbers::pi / 180.0) &&
                component[i] != component[j]) {
                relabel(std::max(component[i], component[j]), std::min(component[i], component[j]));
            }
        }
    }
    std::vector<std::vector<std::uint32_t>> clusters;
    for (std::size_t c = 0; c < o.size(); ++c) {
        std::vector<std::uint32_t> members;
        for (std::size_t i = 0; i < o.size(); ++i) {
            if (component[i] == c) {
                members.push_back(o[i]);
            }
        }
        if (!members.empty()) {
            clusters.push_back(members);
        }
    }
    std::stable_sort(clusters.begin(), clusters.end(), [](const auto& a, const auto& b) { return a.size() > b.size(); });
    return clusters;
}

analysis::AlignedCluster cluster_of(std::vector<std::uint32_t> members, double lambda) {
    analysis::AlignedCluster cluster;
    std::sort(members.begin(), members.end());
    cluster.members = std::move(members);
    cluster.lambda = lambda;
    return cluster;
}

}  // namespace

MNEMO_TEST(aligned_clusters_of_a_stack) {
    // Eight O motifs with stickers on a line along x, 1 sigma apart, directions along z, and edges 0-1, 1-2, 5-6.
    const model::Topology topology = model::make_uniform_topology(8, {6, 1, 4});
    io::Frame frame = empty_frame(topology, 0);
    for (std::uint32_t m = 0; m < 8; ++m) {
        place_motif(frame, topology, m, 5.0 + static_cast<double>(m), 5.0);
    }
    frame.has_graph = true;
    frame.graph = io::GraphSnapshot{std::vector<std::uint8_t>(8, 1), {{0, 1}, {1, 2}, {5, 6}}};
    const analysis::ClusterParams params{1.5, 30.0};
    {
        const analysis::AlignedClusters clusters(topology, frame, params);
        CHECK(clusters.o_motifs() == 8 && clusters.clusters().size() == 1);
        const analysis::AlignedCluster& stack = clusters.clusters().front();
        CHECK(stack.size() == 8 && stack.chains == 8 && stack.bonds == 3 && stack.wraps == 0);
        CHECK_NEAR(stack.lambda, 2.0 / 3.0, 1e-12);
        // Every shuffle deals the same direction to every motif: the null is the stack itself.
        const analysis::ShuffleNull null = clusters.shuffled(20, 3, 8, 0.6);
        CHECK(null.mean_largest == 8.0 && null.q95 == 8.0 && null.q99 == 8.0 && null.qualifying == 1.0);
        CHECK(std::isnan(clusters.shuffled(20, 3, 0, 0.0).qualifying));
        CHECK(std::isnan(clusters.shuffled(0, 3, 8, 0.6).q95));
    }
    // Directions are lines: motif 3 turned end over end stays in the stack.
    place(frame, topology.motif_first[3], 8.0, 5.0, 1.0);
    place(frame, topology.motif_last[3], 8.0, 5.0, -1.0);
    CHECK(sizes_of(analysis::AlignedClusters(topology, frame, params).clusters()) == std::vector<std::size_t>{8});
    // Motif 4 tilted by 45 degrees has no aligned contact: the stack splits into 0-3 and 5-7.
    place_along(frame, topology, 4, {9.0, 5.0, 0.0}, {std::sqrt(0.5), 0.0, std::sqrt(0.5)});
    {
        const analysis::AlignedClusters clusters(topology, frame, params);
        CHECK(sizes_of(clusters.clusters()) == (std::vector<std::size_t>{4, 3, 1}));
        CHECK(clusters.clusters()[0].members == (std::vector<std::uint32_t>{0, 1, 2, 3}));
        CHECK(clusters.clusters()[0].bonds == 2 && clusters.clusters()[1].bonds == 1);
        CHECK(clusters.clusters()[2].members == std::vector<std::uint32_t>{4} && clusters.clusters()[2].bonds == 0);
    }
    // Tilted by 25 degrees it is in contact again; motif 2 turned D splits the stack at 2.
    place_along(frame, topology, 4, {9.0, 5.0, 0.0}, {std::sin(0.4363), 0.0, std::cos(0.4363)});
    CHECK(sizes_of(analysis::AlignedClusters(topology, frame, params).clusters()) == std::vector<std::size_t>{8});
    frame.graph.z[2] = 0;
    {
        const analysis::AlignedClusters clusters(topology, frame, params);
        CHECK(clusters.o_motifs() == 7);
        CHECK(sizes_of(clusters.clusters()) == (std::vector<std::size_t>{5, 2}));
        CHECK(clusters.clusters()[0].bonds == 1 && clusters.clusters()[1].bonds == 1);  // 5-6, and 0-1
    }
    // 1.6 sigma apart, beyond the contact: eight clusters of one.
    for (std::uint32_t m = 0; m < 8; ++m) {
        place_motif(frame, topology, m, 2.0 + 1.6 * static_cast<double>(m), 5.0);
    }
    frame.graph.z.assign(8, 1);
    CHECK(sizes_of(analysis::AlignedClusters(topology, frame, params).clusters()) == std::vector<std::size_t>(8, 1));
    // No graph: no O motif.
    frame.has_graph = false;
    CHECK(analysis::AlignedClusters(topology, frame, params).clusters().empty());
    // A sheared box is refused.
    frame.box[3] = 0.5;
    CHECK_THROWS(analysis::AlignedClusters(topology, frame, params), std::invalid_argument);
}

MNEMO_TEST(aligned_clusters_wrap_around_the_box) {
    // Six motifs at x = 0.5, 1.5, ..., 5.5 in a box of 6: the last meets the first through the boundary, so the
    // stack is a ring around the box along x. The box holds three cells of the contact distance: the cell list.
    const model::Topology topology = model::make_uniform_topology(6, {6, 1, 4});
    io::Frame frame = empty_frame(topology, 0);
    frame.box = {6.0, 6.0, 6.0, 0.0, 0.0, 0.0};
    for (std::uint32_t m = 0; m < 6; ++m) {
        place_motif(frame, topology, m, 0.5 + static_cast<double>(m), 3.0);
    }
    frame.has_graph = true;
    frame.graph = io::GraphSnapshot{std::vector<std::uint8_t>(6, 1), {}};
    const analysis::ClusterParams params{1.5, 30.0};
    {
        const analysis::AlignedClusters clusters(topology, frame, params);
        CHECK(sizes_of(clusters.clusters()) == std::vector<std::size_t>{6});
        CHECK(clusters.clusters().front().wraps == 1);
    }
    // Motif 5 a whole box to the left (the stored positions are unwrapped): the same ring.
    place_motif(frame, topology, 5, -0.5, 3.0);
    CHECK(analysis::AlignedClusters(topology, frame, params).clusters().front().wraps == 1);
    // Without motifs 2 and 3 the rest, 4-5-0-1, crosses the boundary without closing on itself.
    frame.graph.z[2] = frame.graph.z[3] = 0;
    {
        const analysis::AlignedClusters clusters(topology, frame, params);
        CHECK(sizes_of(clusters.clusters()) == std::vector<std::size_t>{4});
        CHECK(clusters.clusters().front().members == (std::vector<std::uint32_t>{0, 1, 4, 5}));
        CHECK(clusters.clusters().front().wraps == 0);
    }
    // Four motifs around a box of 4 along x, too short for three cells: the search over every pair.
    const model::Topology four = model::make_uniform_topology(4, {6, 1, 4});
    io::Frame small = empty_frame(four, 0);
    small.box = {4.0, 20.0, 20.0, 0.0, 0.0, 0.0};
    for (std::uint32_t m = 0; m < 4; ++m) {
        place_motif(small, four, m, 0.5 + static_cast<double>(m), 3.0);
    }
    small.has_graph = true;
    small.graph = io::GraphSnapshot{std::vector<std::uint8_t>(4, 1), {}};
    const analysis::AlignedClusters ring(four, small, params);
    CHECK(sizes_of(ring.clusters()) == std::vector<std::size_t>{4} && ring.clusters().front().wraps == 1);
}

MNEMO_TEST(aligned_clusters_match_a_direct_search) {
    // Random stickers and random directions, positions shifted by whole boxes at random, about 80 % O: the clusters,
    // their lambda and their chains must be those of a direct search over every pair. Box 6 holds three cells of
    // the contact per axis, box 15 nine.
    for (const auto& [chains, edge, angle] : {std::tuple{60U, 6.0, 30.0}, std::tuple{60U, 6.0, 60.0},
                                              std::tuple{400U, 15.0, 30.0}, std::tuple{400U, 15.0, 60.0}}) {
        const model::Topology topology = model::make_uniform_topology(chains, {6, 1, 4});
        io::Frame frame = empty_frame(topology, 0);
        frame.box = {edge, edge, edge, 0.0, 0.0, 0.0};
        rng::Pcg32 random(chains, 17);
        frame.has_graph = true;
        frame.graph.z.assign(chains, 0);
        for (std::uint32_t m = 0; m < chains; ++m) {
            Vec at{};
            for (double& x : at) {
                x = edge * (random.next_unit() + std::floor(3.0 * random.next_unit()) - 1.0);
            }
            const double cos_theta = 2.0 * random.next_unit() - 1.0;
            const double phi = 2.0 * std::numbers::pi * random.next_unit();
            const double sin_theta = std::sqrt(1.0 - cos_theta * cos_theta);
            place_along(frame, topology, m, at, {sin_theta * std::cos(phi), sin_theta * std::sin(phi), cos_theta});
            frame.graph.z[m] = random.next_unit() < 0.8 ? 1 : 0;
        }
        const analysis::AlignedClusters clusters(topology, frame, {1.5, angle});
        const std::vector<std::vector<std::uint32_t>> expected = direct_clusters(topology, frame, 1.5, angle);
        CHECK(clusters.clusters().size() == expected.size());
        bool same = clusters.clusters().size() == expected.size();
        for (std::size_t c = 0; same && c < expected.size(); ++c) {
            const analysis::AlignedCluster& cluster = clusters.clusters()[c];
            same = cluster.members == expected[c] && cluster.chains == cluster.size();  // one motif per chain
            std::array<double, 6> q{};
            for (const std::uint32_t m : cluster.members) {
                const Vec a{frame.position(0, topology.motif_first[m]), frame.position(1, topology.motif_first[m]),
                            frame.position(2, topology.motif_first[m])};
                const Vec b{frame.position(0, topology.motif_last[m]), frame.position(1, topology.motif_last[m]),
                            frame.position(2, topology.motif_last[m])};
                const double length = std::hypot(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
                analysis::add_order(q, {(b[0] - a[0]) / length, (b[1] - a[1]) / length, (b[2] - a[2]) / length});
            }
            same = same && std::abs(cluster.lambda - analysis::lambda_of_sum(q, cluster.size())) < 1e-12;
        }
        CHECK(same);
        const std::vector<std::size_t> sizes = sizes_of(clusters.clusters());
        const analysis::ShuffleNull null = clusters.shuffled(20, 5, 3, 0.4);
        const analysis::ShuffleNull again = clusters.shuffled(20, 5, 3, 0.4);
        CHECK(null.mean_largest == again.mean_largest && null.q95 == again.q95 && null.q99 == again.q99 &&
              null.qualifying == again.qualifying);
        CHECK(null.q95 >= 1.0 && null.q95 <= null.q99 && null.q99 <= static_cast<double>(clusters.o_motifs()));
        test::note(std::format("{} motifs in a box of {} at {} degrees: {} O, {} clusters, largest {}; null mean {:.3g}, "
                               "q95 {}, q99 {}", chains, edge, angle, clusters.o_motifs(), sizes.size(), sizes.front(),
                               null.mean_largest, null.q95, null.q99));
    }
}

MNEMO_TEST(shuffle_null_is_unbiased_for_random_directions) {
    // Directions drawn independently of the positions are exchangeable among the motifs, so the observed largest
    // cluster is one more draw from the shuffle null: over many configurations, its mean equals the mean of the
    // null's mean. 400 configurations of 60 motifs, all O, in a box of 6 at 60 degrees.
    const model::Topology topology = model::make_uniform_topology(60, {6, 1, 4});
    constexpr std::size_t kConfigurations = 400;
    double sum = 0.0;
    double sum2 = 0.0;
    double observed = 0.0;
    for (std::size_t k = 0; k < kConfigurations; ++k) {
        io::Frame frame = empty_frame(topology, k);
        frame.box = {6.0, 6.0, 6.0, 0.0, 0.0, 0.0};
        frame.has_graph = true;
        frame.graph.z.assign(60, 1);
        rng::Pcg32 random(k, 23);
        for (std::uint32_t m = 0; m < 60; ++m) {
            const Vec at{6.0 * random.next_unit(), 6.0 * random.next_unit(), 6.0 * random.next_unit()};
            const double cos_theta = 2.0 * random.next_unit() - 1.0;
            const double phi = 2.0 * std::numbers::pi * random.next_unit();
            const double sin_theta = std::sqrt(1.0 - cos_theta * cos_theta);
            place_along(frame, topology, m, at, {sin_theta * std::cos(phi), sin_theta * std::sin(phi), cos_theta});
        }
        const analysis::AlignedClusters clusters(topology, frame, {1.5, 60.0});
        const double largest = static_cast<double>(clusters.clusters().front().size());
        const double difference = largest - clusters.shuffled(50, k, 0, 0.0).mean_largest;
        observed += largest;
        sum += difference;
        sum2 += difference * difference;
    }
    const auto n = static_cast<double>(kConfigurations);
    const double mean = sum / n;
    const double error = std::sqrt((sum2 / n - mean * mean) / (n - 1.0));
    test::note(std::format("largest cluster, observed minus null mean over {} configurations: {:.3f} +- {:.3f} "
                           "(observed mean {:.3f})", kConfigurations, mean, error, observed / n));
    CHECK(std::abs(mean) < 4.0 * error);
}

MNEMO_TEST(shuffle_null_breaks_an_aligned_stack) {
    // A stack of eight motifs along z, and eight motifs along x far from it and from each other. Dealing the
    // sixteen directions out at random leaves the stack whole with a chance of 2 in C(16, 8) = 12870 per shuffle.
    const model::Topology topology = model::make_uniform_topology(16, {6, 1, 4});
    io::Frame frame = empty_frame(topology, 0);
    for (std::uint32_t m = 0; m < 8; ++m) {
        place_motif(frame, topology, m, 2.0 + static_cast<double>(m), 2.0);
        place_along(frame, topology, 8 + m, {2.0 + 2.0 * static_cast<double>(m), 12.0, 10.0}, {1.0, 0.0, 0.0});
    }
    frame.has_graph = true;
    frame.graph = io::GraphSnapshot{std::vector<std::uint8_t>(16, 1), {}};
    const analysis::AlignedClusters clusters(topology, frame, {1.5, 30.0});
    CHECK(clusters.clusters().front().size() == 8);
    const analysis::ShuffleNull null = clusters.shuffled(100, 11, 8, 0.6);
    test::note(std::format("null of the stack: mean {:.3g}, q95 {}, q99 {}, qualifying {}", null.mean_largest, null.q95,
                           null.q99, null.qualifying));
    CHECK(null.q99 < 8.0 && null.qualifying <= 0.01);
    CHECK(null.mean_largest > 1.0 && null.mean_largest < 8.0);
}

MNEMO_TEST(order_events_follow_persistence) {
    // n_c 4, Q_c 0.5, Delta t_persist 30; frames every 10 tau0, step = 100 time.
    const analysis::OrderThresholds thresholds{4, 0.5, 30.0};
    const auto run = [&](const std::vector<std::vector<analysis::AlignedCluster>>& frames, double quench) {
        analysis::OrderEventTracker tracker(thresholds, quench);
        for (std::size_t k = 0; k < frames.size(); ++k) {
            tracker.add(1000 * k, 10.0 * static_cast<double>(k), frames[k]);
        }
        return tracker.result();
    };
    using Frame = std::vector<analysis::AlignedCluster>;

    // Persistence with turnover of one member per frame: the window opens at 10 and lasts 30 at 40.
    const analysis::OrderEvent slow = run({Frame{cluster_of({0, 1, 2}, 0.6)}, Frame{cluster_of({0, 1, 2, 3}, 0.6)},
                                           Frame{cluster_of({1, 2, 3, 4}, 0.55)}, Frame{cluster_of({2, 3, 4, 5, 6}, 0.6)},
                                           Frame{cluster_of({4, 5, 6, 7}, 0.6)}, Frame{}, Frame{}},
                                          0.0);
    CHECK(slow.found && slow.time == 10.0 && slow.confirmed == 40.0 && slow.start_step == 1000);
    CHECK(slow.start_size == 4 && slow.start_lambda == 0.6 && slow.frames == 7 && slow.last_frame == 60.0);

    // Exactly half kept goes on: the window from 0 lasts 30 at 30.
    const analysis::OrderEvent half = run({Frame{cluster_of({0, 1, 2, 3}, 0.6)}, Frame{cluster_of({2, 3, 4, 5}, 0.6)},
                                           Frame{cluster_of({4, 5, 6, 7}, 0.6)}, Frame{cluster_of({6, 7, 8, 9}, 0.6)}},
                                          0.0);
    CHECK(half.found && half.time == 0.0 && half.confirmed == 30.0);

    // Turnover: every frame keeps one member in four, so every window ends at once. Censored at 100 - 30.
    std::vector<Frame> turnover;
    for (std::uint32_t k = 0; k <= 10; ++k) {
        turnover.push_back(Frame{cluster_of({3 * k, 3 * k + 1, 3 * k + 2, 3 * k + 3}, 0.6)});
    }
    const analysis::OrderEvent churn = run(turnover, 0.0);
    CHECK(!churn.found && churn.time == 70.0 && churn.frames == 11);

    // A frame below Q_c ends the window; a new one opens at 40 and lasts 30 at 70.
    std::vector<Frame> gap(8, Frame{cluster_of({0, 1, 2, 3}, 0.6)});
    gap[3] = Frame{cluster_of({0, 1, 2, 3}, 0.4)};
    const analysis::OrderEvent restarted = run(gap, 0.0);
    CHECK(restarted.found && restarted.time == 40.0 && restarted.confirmed == 70.0);

    // No qualifying frame: censored at t_end - Delta t_persist; a run shorter than that gives a negative time.
    const analysis::OrderEvent none = run(std::vector<Frame>(6, Frame{cluster_of({0, 1, 2}, 0.6)}), 0.0);
    CHECK(!none.found && none.time == 20.0 && none.first_frame == 0.0 && none.last_frame == 50.0);
    CHECK(run(std::vector<Frame>(3, Frame{}), 0.0).time == -10.0);

    // Frames before the quench at 25 are left out, and times run from it: the window opens at 30, 5 after it.
    const analysis::OrderEvent late = run(std::vector<Frame>(7, Frame{cluster_of({0, 1, 2, 3}, 0.6)}), 25.0);
    CHECK(late.found && late.time == 5.0 && late.confirmed == 35.0 && late.frames == 4 && late.first_frame == 5.0);

    // Two windows merging into one cluster: the older one, from 0, goes on and lasts 30 at 30.
    const analysis::OrderEvent merged =
        run({Frame{cluster_of({0, 1, 2, 3}, 0.6)}, Frame{cluster_of({0, 1, 2, 3}, 0.6), cluster_of({10, 11, 12, 13}, 0.6)},
             Frame{cluster_of({0, 1, 2, 3, 10, 11, 12, 13}, 0.6)}, Frame{cluster_of({0, 1, 2, 3, 10, 11, 12, 13}, 0.6)}},
            0.0);
    CHECK(merged.found && merged.time == 0.0 && merged.start_size == 4);

    // Without n_c no event is sought.
    analysis::OrderEventTracker off({0, 0.5, 30.0}, 0.0);
    off.add(0, 0.0, Frame{cluster_of({0, 1, 2, 3}, 0.6)});
    CHECK(!off.result().found && std::isnan(off.result().time) && off.result().frames == 1);

    // The survey of a control: an infinite Delta t_persist ends no window, and every window is listed, the one cut by
    // the frame below Q_c and the one still open at the end.
    analysis::OrderEventTracker survey({4, 0.5, std::numeric_limits<double>::infinity()}, 0.0);
    for (std::size_t k = 0; k < gap.size(); ++k) {
        survey.add(1000 * k, 10.0 * static_cast<double>(k), gap[k]);
    }
    const std::vector<analysis::OrderEventTracker::WindowRecord> windows = survey.windows();
    CHECK(!survey.found() && windows.size() == 2);
    CHECK(windows[0].start == 0.0 && windows[0].last == 20.0 && !windows[0].open && windows[0].start_size == 4);
    CHECK(windows[1].start == 40.0 && windows[1].last == 70.0 && windows[1].open && windows[1].start_step == 4000);
}

MNEMO_TEST(threshold_rule_on_hand_made_controls) {
    // Three control runs of 101 frames 1 tau0 apart: largest clusters of at most 3 O motifs but in two frames 6, so
    // 99 % of the 303 frames hold at most 3 and n_c = 4. Windows at n_c last 0 and 30 (run a) and 10 (run b), so
    // Delta t_persist = 30, the largest of three.
    using Window = analysis::OrderEventTracker::WindowRecord;
    std::vector<analysis::ControlRun> runs(3);
    for (analysis::ControlRun& run : runs) {
        for (std::size_t k = 0; k <= 100; ++k) {
            run.largest.push_back(1 + k % 3);
        }
        run.last_frame = 100.0;
    }
    runs[0].largest[50] = runs[1].largest[60] = 6;
    runs[0].windows = {Window{0, 0.0, 0.0, 4, 0.6, false}, Window{0, 50.0, 80.0, 5, 0.6, false}};
    runs[1].windows = {Window{0, 10.0, 20.0, 4, 0.5, false}};
    CHECK(analysis::size_threshold(runs) == 4);
    CHECK(analysis::persist_threshold(runs) == 30.0);
    // T_obs = 100 - 30: run a's window of 30 from 50 is an event, so one false alarm in three.
    const analysis::FalseAlarms alarms = analysis::false_alarms(runs, 30.0, 0.0);
    CHECK(alarms.t_obs == 70.0 && alarms.runs == 3 && alarms.events == 1);
    // With T_obs = 40 that window starts too late.
    CHECK(analysis::false_alarms(runs, 30.0, 40.0).events == 0);
    // At most 5 %: the longest window's duration plus one frame interval.
    CHECK(analysis::persist_for_rate(runs, 30.0, 1.0, 0.05, 0.0) == 31.0);
    CHECK(analysis::persist_for_rate(runs, 30.0, 10.0, 0.05, 0.0) == 40.0);
    // A run shorter than Delta t_persist is left out; without frames or windows the rule falls back to 2 and 0.
    runs[2].last_frame = 20.0;
    CHECK(analysis::false_alarms(runs, 30.0, 0.0).runs == 2);
    CHECK(analysis::size_threshold(std::vector<analysis::ControlRun>{}) == 2);
    CHECK(analysis::persist_threshold(std::vector<analysis::ControlRun>(2)) == 0.0);
}

MNEMO_TEST(kaplan_meier_matches_a_hand_calculation) {
    // Events at 2, 4, 4 and 7; censored at 3, 4 and 8. S = 6/7 after 2, 6/7 * 3/5 = 18/35 after 4 (the censoring
    // at 4 still at risk there), 9/35 after 7.
    const std::vector<analysis::SurvivalTime> times{{4.0, true}, {3.0, false}, {2.0, true}, {7.0, true},
                                                    {4.0, false}, {8.0, false}, {4.0, true}};
    const std::vector<analysis::SurvivalStep> steps = analysis::kaplan_meier(times);
    CHECK(steps.size() == 5);
    CHECK(steps[0].time == 2.0 && steps[0].at_risk == 7 && steps[0].events == 1 && steps[0].censored == 0);
    CHECK(steps[1].time == 3.0 && steps[1].at_risk == 6 && steps[1].events == 0 && steps[1].censored == 1);
    CHECK(steps[2].time == 4.0 && steps[2].at_risk == 5 && steps[2].events == 2 && steps[2].censored == 1);
    CHECK(steps[3].time == 7.0 && steps[3].at_risk == 2 && steps[3].events == 1);
    CHECK(steps[4].time == 8.0 && steps[4].at_risk == 1 && steps[4].censored == 1);
    CHECK_NEAR(steps[2].survival, 18.0 / 35.0, 1e-15);
    CHECK_NEAR(steps[4].survival, 9.0 / 35.0, 1e-15);
    CHECK(analysis::survival_at(steps, 1.9) == 1.0);
    CHECK_NEAR(analysis::survival_at(steps, 2.0), 6.0 / 7.0, 1e-15);
    CHECK_NEAR(analysis::survival_at(steps, 5.0), 18.0 / 35.0, 1e-15);
    CHECK_NEAR(analysis::survival_at(steps, 100.0), 9.0 / 35.0, 1e-15);
    // The area: 2 + 2 (6/7) + 3 (18/35) + 9/35 = 193/35 up to 8; 2 + 6/7 up to 3; 1 up to 1.
    CHECK_NEAR(analysis::restricted_mean(steps, 8.0), 193.0 / 35.0, 1e-14);
    CHECK_NEAR(analysis::restricted_mean(steps, 3.0), 20.0 / 7.0, 1e-14);
    CHECK_NEAR(analysis::restricted_mean(steps, 1.0), 1.0, 1e-15);

    const analysis::SurvivalIntervals intervals = analysis::bootstrap_survival(times, 5.0, 2000, 0.95, 9);
    const analysis::SurvivalIntervals again = analysis::bootstrap_survival(times, 5.0, 2000, 0.95, 9);
    CHECK(intervals.probability_low == again.probability_low && intervals.mean_high == again.mean_high);
    CHECK(intervals.probability_low <= 17.0 / 35.0 && 17.0 / 35.0 <= intervals.probability_high);
    CHECK(intervals.probability_low < intervals.probability_high && intervals.mean_low < intervals.mean_high);
    test::note(std::format("bootstrap of P(T <= 5) = {:.4f}: {:.4f}-{:.4f}; restricted mean {:.4f}: {:.4f}-{:.4f}",
                           17.0 / 35.0, intervals.probability_low, intervals.probability_high,
                           analysis::restricted_mean(steps, 5.0), intervals.mean_low, intervals.mean_high));
    // Every run with an event before the horizon: the bootstrap interval collapses to 1, Wilson's does not.
    const std::vector<analysis::SurvivalTime> all{{1.0, true}, {2.0, true}, {3.0, true}};
    const analysis::SurvivalIntervals collapsed = analysis::bootstrap_survival(all, 10.0, 200, 0.95, 1);
    CHECK(collapsed.probability_low == 1.0 && collapsed.probability_high == 1.0);
    // Wilson: [0, z^2 / (n + z^2)] for none of n, [n / (n + z^2), 1] for all, and 0.2152-0.7848 for 4 of 8.
    constexpr double z = 1.959963984540054;
    CHECK_NEAR(analysis::wilson_interval(0, 8, z).low, 0.0, 1e-15);
    CHECK_NEAR(analysis::wilson_interval(0, 8, z).high, z * z / (8.0 + z * z), 1e-15);
    CHECK_NEAR(analysis::wilson_interval(8, 8, z).low, 8.0 / (8.0 + z * z), 1e-15);
    CHECK_NEAR(analysis::wilson_interval(4, 8, z).low, 0.2152, 5e-5);
    CHECK_NEAR(analysis::wilson_interval(4, 8, z).high, 0.7848, 5e-5);
}

MNEMO_TEST(order_survival_command_reads_replicas) {
    // Three short sticker runs in runs/r0-r2, then -order-survival over the directory and over a list of two.
    const test::TempDir dir("order_survival");
    for (std::uint64_t seed = 1; seed <= 3; ++seed) {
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
        run.out_dir = (dir.path() / "runs" / std::format("r{}", seed - 1)).string();
        run.quiet = true;
        CHECK(app::run_md(run) == 0);
    }
    const auto lines = [](const std::filesystem::path& path) {
        std::ifstream in(path);
        std::size_t count = 0;
        for (std::string line; std::getline(in, line);) {
            ++count;
        }
        return count;
    };
    cli::Options survival;
    survival.command = cli::Command::kOrderSurvival;
    survival.order_runs = (dir.path() / "runs").string();
    survival.order_size = 2;
    survival.order_persist = 0.5;  // two frame intervals
    survival.threads = 2;
    survival.out_dir = (dir.path() / "survival").string();
    survival.quiet = true;
    CHECK(app::run_order_survival(survival) == 0);
    CHECK(lines(dir.path() / "survival" / "order_events.csv") == 1 + 3);
    CHECK(lines(dir.path() / "survival" / "order_summary.csv") == 1 + 1);
    CHECK(lines(dir.path() / "survival" / "order_survival.csv") >= 1 + 1);

    std::ofstream(dir.path() / "runs" / "two.txt") << "# replicas\nr0\n  r2   # the third\n\n";
    survival.order_runs = (dir.path() / "runs" / "two.txt").string();
    survival.out_dir = (dir.path() / "two").string();
    CHECK(app::run_order_survival(survival) == 0);
    CHECK(lines(dir.path() / "two" / "order_events.csv") == 1 + 2);

    // -order-thresholds over the same runs as a control: thresholds.in, which -a reads back, then -order-survival
    // with those thresholds.
    cli::Options thresholds;
    thresholds.command = cli::Command::kOrderThresholds;
    thresholds.order_runs = (dir.path() / "runs").string();
    thresholds.threads = 2;
    thresholds.out_dir = (dir.path() / "thresholds").string();
    thresholds.quiet = true;
    CHECK(app::run_order_thresholds(thresholds) == 0);
    CHECK(lines(dir.path() / "thresholds" / "thresholds.csv") == 1 + 1);
    CHECK(lines(dir.path() / "thresholds" / "largest_sizes.csv") >= 1 + 1);
    CHECK(std::filesystem::exists(dir.path() / "thresholds" / "windows.csv"));
    cli::Options locked;
    cli::apply_arg_file(dir.path() / "thresholds" / "thresholds.in", locked);
    CHECK(locked.order_size >= 2 && locked.order_q == 0.0 && locked.order_persist >= 0.0);
    CHECK(locked.order_contact == 1.5 && locked.order_angle == 30.0);
    locked.command = cli::Command::kOrderSurvival;
    locked.order_runs = (dir.path() / "runs").string();
    locked.out_dir = (dir.path() / "locked").string();
    locked.quiet = true;
    CHECK(app::run_order_survival(locked) == 0);
    CHECK(lines(dir.path() / "locked" / "order_events.csv") == 1 + 3);

    // -analyze writes the per-frame tables always, and order_event.csv only with -order-size.
    cli::Options analyze;
    analyze.command = cli::Command::kAnalyze;
    analyze.analyze_dir = (dir.path() / "runs" / "r0").string();
    analyze.out_dir = (dir.path() / "analysis").string();
    analyze.quiet = true;
    CHECK(app::run_analyze(analyze) == 0);
    CHECK(lines(dir.path() / "analysis" / "clusters.csv") == 1 + 9);  // frames 0, 50, ..., 400
    CHECK(std::filesystem::exists(dir.path() / "analysis" / "cluster_list.csv"));
    CHECK(!std::filesystem::exists(dir.path() / "analysis" / "order_event.csv"));
    analyze.order_size = 2;
    CHECK(app::run_analyze(analyze) == 0);
    CHECK(lines(dir.path() / "analysis" / "order_event.csv") == 1 + 1);
}

}  // namespace mnemo

// Dense SPD kernels, effective resistances on the reduced sticker network, R2 of two chains and the bead-level
// reference (docs/analysis.md, "Second link: risk set, anchors and resistances").
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <limits>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

#include "graph/bead_reference.hpp"
#include "graph/frame_graph.hpp"
#include "graph/resistance.hpp"
#include "graph/sticker_chains.hpp"
#include "linalg/spd.hpp"
#include "model/topology.hpp"
#include "rng/pcg32.hpp"
#include "simd/isa.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"

namespace mnemo {
namespace {

using linalg::WeightedEdge;

// The kernel sets this CPU can run: scalar, and AVX2 when present.
std::vector<linalg::SpdKernels> kernel_sets() {
    std::vector<linalg::SpdKernels> sets{linalg::spd_kernels(simd::Isa::kScalar)};
    if (simd::supports(simd::detect_cpu_features(), simd::Isa::kAvx2)) {
        sets.push_back(linalg::spd_kernels(simd::Isa::kAvx2));
    }
    return sets;
}

double relative(double a, double b) { return std::abs(a - b) / std::max(std::abs(b), 1e-300); }

// Eigen-decomposition of a symmetric matrix by cyclic Jacobi rotations, then the pseudo-inverse with the zero
// mode (the constant vector of a connected Laplacian) left out: a road to R that shares nothing with Cholesky.
std::vector<double> jacobi_pseudoinverse(std::vector<double> a, std::size_t n) {
    std::vector<double> v(n * n, 0.0);
    for (std::size_t k = 0; k < n; ++k) {
        v[k * n + k] = 1.0;
    }
    for (int sweep = 0; sweep < 100; ++sweep) {
        double off = 0.0;
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                off += a[p * n + q] * a[p * n + q];
            }
        }
        if (off < 1e-30) {
            break;
        }
        for (std::size_t p = 0; p < n; ++p) {
            for (std::size_t q = p + 1; q < n; ++q) {
                const double apq = a[p * n + q];
                if (std::abs(apq) < 1e-300) {
                    continue;
                }
                const double theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                const double t = (theta >= 0.0 ? 1.0 : -1.0) / (std::abs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0);
                const double s = t * c;
                for (std::size_t k = 0; k < n; ++k) {
                    const double akp = a[k * n + p];
                    const double akq = a[k * n + q];
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                }
                for (std::size_t k = 0; k < n; ++k) {
                    const double apk = a[p * n + k];
                    const double aqk = a[q * n + k];
                    a[p * n + k] = c * apk - s * aqk;
                    a[q * n + k] = s * apk + c * aqk;
                }
                for (std::size_t k = 0; k < n; ++k) {
                    const double vkp = v[k * n + p];
                    const double vkq = v[k * n + q];
                    v[k * n + p] = c * vkp - s * vkq;
                    v[k * n + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    double largest = 0.0;
    for (std::size_t k = 0; k < n; ++k) {
        largest = std::max(largest, std::abs(a[k * n + k]));
    }
    std::vector<double> pinv(n * n, 0.0);
    for (std::size_t k = 0; k < n; ++k) {
        const double lambda = a[k * n + k];
        if (std::abs(lambda) < 1e-10 * largest) {
            continue;  // the zero mode
        }
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                pinv[i * n + j] += v[i * n + k] * v[j * n + k] / lambda;
            }
        }
    }
    return pinv;
}

std::vector<double> laplacian(std::size_t n, const std::vector<WeightedEdge>& edges) {
    std::vector<double> l(n * n, 0.0);
    for (const WeightedEdge& e : edges) {
        l[e.a * n + e.a] += e.conductance;
        l[e.b * n + e.b] += e.conductance;
        l[e.a * n + e.b] -= e.conductance;
        l[e.b * n + e.a] -= e.conductance;
    }
    return l;
}

// A random connected graph: a random spanning tree plus extra edges, conductances in [0.05, 3].
std::vector<WeightedEdge> random_connected_graph(std::size_t n, std::size_t extra, rng::Pcg32& rng) {
    std::vector<WeightedEdge> edges;
    for (std::uint32_t k = 1; k < n; ++k) {
        edges.push_back({static_cast<std::uint32_t>(rng.next_u32() % k), k, 0.05 + 2.95 * rng.next_unit()});
    }
    for (std::size_t e = 0; e < extra; ++e) {
        const auto a = static_cast<std::uint32_t>(rng.next_u32() % n);
        const auto b = static_cast<std::uint32_t>(rng.next_u32() % n);
        if (a != b) {
            edges.push_back({a, b, 0.05 + 2.95 * rng.next_unit()});
        }
    }
    return edges;
}

// A random graph on the motifs: each motif at most two edges, no edge twice, about `edges` edges tried.
io::GraphSnapshot random_snapshot(std::size_t motifs, std::size_t edges, rng::Pcg32& rng) {
    io::GraphSnapshot snapshot;
    snapshot.z.resize(motifs);
    for (std::uint8_t& z : snapshot.z) {
        z = static_cast<std::uint8_t>(rng.next_u32() % 2);
    }
    std::vector<int> degree(motifs, 0);
    std::set<std::pair<std::uint32_t, std::uint32_t>> chosen;
    for (std::size_t tries = 0; tries < 20 * edges && chosen.size() < edges; ++tries) {
        auto a = static_cast<std::uint32_t>(rng.next_u32() % motifs);
        auto b = static_cast<std::uint32_t>(rng.next_u32() % motifs);
        if (a == b || degree[a] >= 2 || degree[b] >= 2) {
            continue;
        }
        if (a > b) {
            std::swap(a, b);
        }
        if (chosen.insert({a, b}).second) {
            ++degree[a];
            ++degree[b];
        }
    }
    for (const auto& [a, b] : chosen) {
        snapshot.edges.push_back({a, b});
    }
    return snapshot;
}

// R between sticker beads on the whole bead network (no reduction), by the pseudo-inverse of its Laplacian
// restricted to a connected component: the definition the reduction must reproduce.
double bead_network_resistance(const model::Topology& topology, const io::GraphSnapshot& snapshot, double w,
                               std::uint32_t a, std::uint32_t b) {
    const std::size_t beads = topology.bead_count();
    std::vector<WeightedEdge> edges;
    for (std::size_t c = 0; c < topology.chain_count; ++c) {
        for (std::uint32_t k = topology.chain_begin[c]; k + 1 < topology.chain_begin[c + 1]; ++k) {
            edges.push_back({k, k + 1, 1.0});
        }
    }
    for (const auto& edge : snapshot.edges) {
        edges.push_back({topology.motif_sticker[edge[0]], topology.motif_sticker[edge[1]], w});
    }
    // Restrict to the component of a's bead.
    std::vector<std::uint32_t> parent(beads);
    for (std::uint32_t k = 0; k < beads; ++k) {
        parent[k] = k;
    }
    const auto find = [&](std::uint32_t x) {
        while (parent[x] != x) {
            x = parent[x] = parent[parent[x]];
        }
        return x;
    };
    for (const WeightedEdge& e : edges) {
        parent[find(e.a)] = find(e.b);
    }
    const std::uint32_t root = find(topology.motif_sticker[a]);
    if (find(topology.motif_sticker[b]) != root) {
        return std::numeric_limits<double>::infinity();
    }
    std::vector<std::int64_t> local(beads, -1);
    std::size_t n = 0;
    for (std::uint32_t k = 0; k < beads; ++k) {
        if (find(k) == root) {
            local[k] = static_cast<std::int64_t>(n++);
        }
    }
    std::vector<WeightedEdge> component;
    for (const WeightedEdge& e : edges) {
        if (local[e.a] >= 0) {
            component.push_back({static_cast<std::uint32_t>(local[e.a]), static_cast<std::uint32_t>(local[e.b]),
                                 e.conductance});
        }
    }
    const std::vector<double> l = laplacian(n, component);
    // Ground the last node and invert with Gauss-Jordan (another road again).
    std::vector<double> grounded((n - 1) * (n - 1));
    for (std::size_t i = 0; i + 1 < n; ++i) {
        for (std::size_t j = 0; j + 1 < n; ++j) {
            grounded[i * (n - 1) + j] = l[i * n + j];
        }
    }
    const std::vector<double> g = graph::gauss_jordan_inverse(grounded, n - 1, 1e-14);
    const auto x = static_cast<std::size_t>(local[topology.motif_sticker[a]]);
    const auto y = static_cast<std::size_t>(local[topology.motif_sticker[b]]);
    const auto entry = [&](std::size_t i, std::size_t j) { return i + 1 >= n || j + 1 >= n ? 0.0 : g[i * (n - 1) + j]; };
    return entry(x, x) + entry(y, y) - 2.0 * entry(x, y);
}

}  // namespace

MNEMO_TEST(spd_resistance_of_a_line_a_ring_series_and_parallel) {
    for (const linalg::SpdKernels& kernels : kernel_sets()) {
        std::vector<double> scratch;
        linalg::LaplacianTail tail;
        // A line of 9 unit resistors: R = number of bonds between the nodes.
        std::vector<WeightedEdge> line;
        for (std::uint32_t k = 0; k + 1 < 10; ++k) {
            line.push_back({k, k + 1, 1.0});
        }
        tail.build(10, line, 10, kernels, scratch);
        for (std::size_t x = 0; x < 10; ++x) {
            for (std::size_t y = 0; y < 10; ++y) {
                CHECK_NEAR(tail.resistance(x, y), std::abs(static_cast<double>(x) - static_cast<double>(y)), 1e-13);
            }
        }
        // A ring of n unit resistors: R = k (n - k) / n, from every node to every other, queried last 7 only.
        for (const std::size_t n : {3U, 8U, 13U, 64U}) {
            std::vector<WeightedEdge> ring;
            for (std::uint32_t k = 0; k < n; ++k) {
                ring.push_back({k, static_cast<std::uint32_t>((k + 1) % n), 1.0});
            }
            const std::size_t f = std::min<std::size_t>(n, 7);
            tail.build(n, ring, f, kernels, scratch);
            for (std::size_t x = n - f; x < n; ++x) {
                for (std::size_t y = n - f; y < n; ++y) {
                    const double k = static_cast<double>(x > y ? x - y : y - x);
                    CHECK_NEAR(tail.resistance(x, y), k * (static_cast<double>(n) - k) / static_cast<double>(n), 1e-12);
                }
            }
        }
        // Nodes 0-1 (c = 2) and 1-2 (c = 4) in series, 0.5 + 0.25 = 0.75, in parallel with 0-2 (c = 0.5, R = 2).
        const std::vector<WeightedEdge> mixed{{0, 1, 2.0}, {1, 2, 4.0}, {0, 2, 0.5}};
        tail.build(3, mixed, 3, kernels, scratch);
        CHECK_NEAR(tail.resistance(0, 2), 1.0 / (1.0 / 0.75 + 1.0 / 2.0), 1e-14);
        // A balanced Wheatstone bridge: the bridge 1-2 carries no current, so R(0, 3) = (1 + 1) || (2 + 2) = 4 / 3,
        // whatever its conductance; with only nodes 2 and 3 queried, node 0 still grounds the rest.
        const std::vector<WeightedEdge> bridge{{0, 1, 1.0}, {1, 3, 1.0}, {0, 2, 0.5}, {2, 3, 0.5}, {1, 2, 7.0}};
        tail.build(4, bridge, 4, kernels, scratch);
        CHECK_NEAR(tail.resistance(0, 3), 4.0 / 3.0, 1e-14);
        const double r23 = tail.resistance(2, 3);
        tail.build(4, bridge, 2, kernels, scratch);
        CHECK_NEAR(tail.resistance(2, 3), r23, 1e-14);
        // A ladder of two rungs (a 2 x 2 square, unit edges) plus its diagonal: R across the diagonal = 1 || 1 || 1... by
        // symmetry the square gives 1 between opposite corners, and the diagonal edge of 1 in parallel halves it.
        const std::vector<WeightedEdge> square{{0, 1, 1.0}, {1, 3, 1.0}, {0, 2, 1.0}, {2, 3, 1.0}, {0, 3, 1.0}};
        tail.build(4, square, 4, kernels, scratch);
        CHECK_NEAR(tail.resistance(0, 3), 0.5, 1e-14);
    }
}

MNEMO_TEST(spd_resistance_matches_the_jacobi_pseudoinverse_on_random_graphs) {
    rng::Pcg32 rng(20261203, 7);
    double worst = 0.0;
    double worst_simd = 0.0;
    const std::vector<linalg::SpdKernels> sets = kernel_sets();
    for (int trial = 0; trial < 12; ++trial) {
        const std::size_t n = 2 + rng.next_u32() % 40;
        const std::vector<WeightedEdge> edges = random_connected_graph(n, rng.next_u32() % (2 * n), rng);
        const std::vector<double> pinv = jacobi_pseudoinverse(laplacian(n, edges), n);
        const std::size_t f = 1 + rng.next_u32() % n;
        std::vector<double> scratch;
        std::vector<linalg::LaplacianTail> tails(sets.size());
        for (std::size_t s = 0; s < sets.size(); ++s) {
            tails[s].build(n, edges, f, sets[s], scratch);
        }
        for (std::size_t x = n - f; x < n; ++x) {
            for (std::size_t y = n - f; y < n; ++y) {
                if (x == y) {
                    continue;
                }
                const double expected = pinv[x * n + x] + pinv[y * n + y] - 2.0 * pinv[x * n + y];
                worst = test::worst_of(worst, relative(tails[0].resistance(x, y), expected));
                if (sets.size() > 1) {
                    worst_simd =
                        test::worst_of(worst_simd, relative(tails[1].resistance(x, y), tails[0].resistance(x, y)));
                }
            }
        }
    }
    test::note(std::format("random graphs: Cholesky vs Jacobi pseudo-inverse {:.2e}, AVX2 vs scalar {:.2e}", worst,
                           worst_simd));
    CHECK(worst < 1e-10);
    CHECK(worst_simd < 1e-13);
}

MNEMO_TEST(spd_refuses_a_graph_that_falls_apart_and_bad_edges) {
    for (const linalg::SpdKernels& kernels : kernel_sets()) {
        std::vector<double> scratch;
        linalg::LaplacianTail tail;
        const std::vector<WeightedEdge> apart{{0, 1, 1.0}, {2, 3, 1.0}};
        CHECK_THROWS(tail.build(4, apart, 4, kernels, scratch), std::domain_error);
        const std::vector<WeightedEdge> negative{{0, 1, -1.0}};
        CHECK_THROWS(tail.build(2, negative, 2, kernels, scratch), std::invalid_argument);
        const std::vector<WeightedEdge> loop{{1, 1, 1.0}};
        CHECK_THROWS(tail.build(2, loop, 2, kernels, scratch), std::invalid_argument);
        CHECK_THROWS(tail.build(1, {}, 1, kernels, scratch), std::invalid_argument);
    }
    CHECK(linalg::padded_stride(512) % 64 != 0);
    CHECK(linalg::padded_stride(511) % 4 == 0);
    CHECK(linalg::padded_stride(5) >= 5);
}

MNEMO_TEST(network_resistance_equals_the_unreduced_bead_network) {
    // 7 chains of 18 beads with 3 motifs of 2 beads: spacers at both ends and between stickers, so the reduction
    // drops chain ends and joins spacer runs.
    const model::Topology topology = model::make_uniform_topology(7, {18, 3, 2});
    const graph::StickerChains chains = graph::StickerChains::of(topology);
    rng::Pcg32 rng(5, 11);
    double worst = 0.0;
    double worst_simd = 0.0;
    std::size_t compared = 0;
    std::size_t apart = 0;
    const std::vector<linalg::SpdKernels> sets = kernel_sets();
    for (int trial = 0; trial < 20; ++trial) {
        const io::GraphSnapshot snapshot = random_snapshot(chains.motifs(), 2 + rng.next_u32() % 12, rng);
        const graph::FrameGraph frame(chains, snapshot);
        std::vector<std::uint8_t> query(chains.motifs());
        for (std::uint8_t& q : query) {
            q = static_cast<std::uint8_t>(rng.next_u32() % 3 != 0);
        }
        for (const double w : {0.75, 1.3}) {
            std::vector<double> scratch;
            std::vector<graph::NetworkResistance> nets;
            for (const linalg::SpdKernels& kernels : sets) {
                nets.emplace_back(frame, w, query, kernels, scratch);
            }
            for (std::uint32_t a = 0; a < chains.motifs(); ++a) {
                for (std::uint32_t b = a + 1; b < chains.motifs(); ++b) {
                    if (query[a] == 0 || query[b] == 0) {
                        continue;
                    }
                    const double expected = bead_network_resistance(topology, snapshot, w, a, b);
                    const double got = nets[0].resistance(a, b);
                    if (std::isinf(expected)) {
                        CHECK(std::isinf(got));
                        ++apart;
                        continue;
                    }
                    worst = test::worst_of(worst, relative(got, expected));
                    if (nets.size() > 1) {
                        worst_simd = test::worst_of(worst_simd, relative(nets[1].resistance(a, b), got));
                    }
                    ++compared;
                }
            }
        }
    }
    test::note(std::format("Kron-reduced vs bead network: {} pairs (+{} apart), worst {:.2e}, AVX2 vs scalar {:.2e}",
                           compared, apart, worst, worst_simd));
    CHECK(compared > 1000);
    CHECK(apart > 0);
    CHECK(worst < 1e-12);
    CHECK(worst_simd < 1e-13);
}

MNEMO_TEST(two_chain_resistance_reference_rayleigh_and_tree_identity) {
    const model::Topology topology = model::make_uniform_topology(6, {32, 4, 4});  // stickers 5, 12, 19, 26
    const graph::StickerChains chains = graph::StickerChains::of(topology);
    CHECK(chains.bead[0] == 5 && chains.bead[3] == 26 && chains.bead[4] == 37);
    rng::Pcg32 rng(17, 3);
    double worst_reference = 0.0;
    double worst_tree = 0.0;
    std::size_t trees = 0;
    std::size_t rows = 0;
    const linalg::SpdKernels kernels = kernel_sets().back();
    for (int trial = 0; trial < 40; ++trial) {
        const io::GraphSnapshot snapshot = random_snapshot(chains.motifs(), 3 + rng.next_u32() % 10, rng);
        const graph::FrameGraph frame(chains, snapshot);
        std::vector<std::uint8_t> query(chains.motifs(), 1);
        for (const double w : {0.75, 1.3}) {
            std::vector<double> scratch;
            const graph::NetworkResistance net(frame, w, query, kernels, scratch);
            for (const graph::ChainPair& pair : frame.pairs()) {
                graph::TwoChainResistance two;
                two.build(frame, pair, w, kernels, scratch);
                const graph::BeadTwoChainReference reference(topology, frame, pair, w);
                const bool loop = frame.has_loop(pair.lower) || frame.has_loop(pair.upper);
                for (std::uint32_t a = chains.first_motif[pair.lower]; a < chains.first_motif[pair.lower + 1]; ++a) {
                    for (std::uint32_t b = chains.first_motif[pair.upper]; b < chains.first_motif[pair.upper + 1]; ++b) {
                        const double r2 = two.resistance(a, b);
                        const double r = net.resistance(a, b);
                        const double l = static_cast<double>(graph::backbone_path(chains, a, b, frame.anchors(pair))) +
                                         1.0 / w;
                        worst_reference = test::worst_of(worst_reference, relative(r2, reference.resistance(a, b)));
                        CHECK(r <= r2 * (1.0 + 1e-12));  // Rayleigh: the whole network has more paths
                        CHECK(r2 <= l * (1.0 + 1e-12));  // the two-chain graph has more paths than one anchor
                        if (pair.count == 1 && !loop) {
                            worst_tree = test::worst_of(worst_tree, relative(r2, l));  // a tree: one path
                            ++trees;
                        }
                        ++rows;
                    }
                }
            }
        }
    }
    test::note(std::format("R2: {} rows vs bead-level Gauss-Jordan {:.2e}; R2 = L on {} tree rows to {:.2e}", rows,
                           worst_reference, trees, worst_tree));
    CHECK(rows > 500);
    CHECK(trees > 100);
    CHECK(worst_reference < 1e-12);
    CHECK(worst_tree < 1e-13);
}

MNEMO_TEST(frame_graph_anchors_loops_and_backbone_path) {
    const model::Topology topology = model::make_uniform_topology(3, {32, 4, 4});
    const graph::StickerChains chains = graph::StickerChains::of(topology);
    io::GraphSnapshot snapshot;
    snapshot.z.assign(12, 0);
    snapshot.z[5] = 1;
    // Chain 0: motifs 0-3, chain 1: 4-7, chain 2: 8-11. Edges 1-6 and 3-4 join chains 0 and 1, 5-7 is a loop on
    // chain 1, 2-9 joins chains 0 and 2.
    snapshot.edges = {{1, 6}, {2, 9}, {3, 4}, {5, 7}};
    const graph::FrameGraph frame(chains, snapshot);
    CHECK(frame.pairs().size() == 2);
    CHECK(frame.pairs()[0].lower == 0 && frame.pairs()[0].upper == 1 && frame.pairs()[0].count == 2);
    CHECK(frame.pairs()[1].lower == 0 && frame.pairs()[1].upper == 2 && frame.pairs()[1].count == 1);
    CHECK(!frame.has_loop(0) && frame.has_loop(1) && !frame.has_loop(2));
    CHECK(frame.degree(5) == 1 && frame.degree(0) == 0 && frame.label(5) == 1);
    CHECK(frame.linked(6, 1) && !frame.linked(0, 4));
    // Motif 0 (bead 5) to motif 5 (bead 32 + 12): through 1-6 (beads 12, 51): 7 + 7 = 14; through 3-4 (26, 37):
    // 21 + 7 = 28. So Lraw = 14.
    CHECK(graph::backbone_path(chains, 0, 5, frame.anchors(frame.pairs()[0])) == 14);
    io::GraphSnapshot third = snapshot;
    third.edges.push_back({1, 10});
    std::sort(third.edges.begin(), third.edges.end());
    third.edges.push_back({1, 11});
    CHECK_THROWS(graph::FrameGraph(chains, third), std::invalid_argument);
    // A topology whose motifs are not numbered chain by chain is refused.
    model::Topology bad = topology;
    std::swap(bad.motif_sticker[0], bad.motif_sticker[1]);
    CHECK_THROWS((void)graph::StickerChains::of(bad), std::invalid_argument);
}

}  // namespace mnemo

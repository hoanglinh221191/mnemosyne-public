#include "analysis/components.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <utility>

#include "analysis/shuffle.hpp"

namespace mnemo::analysis {
namespace {

using Vec = std::array<double, 3>;

constexpr std::uint32_t kNone = std::numeric_limits<std::uint32_t>::max();

double dot(const Vec& a, const Vec& b) noexcept { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

Vec unit(const Vec& v) noexcept {
    const double length = std::sqrt(dot(v, v));
    return length > 0.0 ? Vec{v[0] / length, v[1] / length, v[2] / length} : Vec{0.0, 0.0, 0.0};
}

// An O-O edge between O motifs i and j (indices among the frame's O motifs) of component c.
struct Edge {
    std::uint32_t i = 0;
    std::uint32_t j = 0;
    std::uint32_t c = 0;
};

// Pbar2 of every component with directions dealt by `dealt` (the identity for the frame as it is), into `means`.
// The observed values and the shuffles go through this one sum, so a deal that gives a component back its own
// directions gives it back its own Pbar2 to the last bit, and the strict test fails on it.
void mean_p2(const std::vector<Edge>& edges, const std::vector<Vec>& directions, const std::vector<std::uint32_t>& dealt,
             const std::vector<OComponent>& components, std::vector<double>& means) {
    means.assign(components.size(), 0.0);
    for (const Edge& edge : edges) {
        const double c = dot(directions[dealt[edge.i]], directions[dealt[edge.j]]);
        means[edge.c] += 1.5 * c * c - 0.5;
    }
    for (std::size_t c = 0; c < components.size(); ++c) {
        means[c] = components[c].edges > 0 ? means[c] / static_cast<double>(components[c].edges) : OComponent::kNan;
    }
}

}  // namespace

OComponents::OComponents(const model::Topology& topology, const io::Frame& frame, std::size_t shuffles,
                         std::uint64_t seed) {
    const auto motifs = static_cast<std::uint32_t>(topology.motif_count());
    if (!frame.has_graph) {
        return;
    }
    if (frame.graph.z.size() != motifs) {
        throw std::invalid_argument("a frame's graph does not have the topology's motif count");
    }
    const std::vector<std::uint8_t>& z = frame.graph.z;
    const auto position = [&frame](std::size_t bead) {
        return Vec{frame.position(0, bead), frame.position(1, bead), frame.position(2, bead)};
    };

    // The O motifs in motif order, with their directions; the stored positions are unwrapped.
    std::vector<std::uint32_t> index(motifs, kNone);  // of each O motif among them
    std::vector<std::uint32_t> motif_of;
    std::vector<Vec> directions;
    for (std::uint32_t m = 0; m < motifs; ++m) {
        if (z[m] == 0) {
            continue;
        }
        index[m] = static_cast<std::uint32_t>(motif_of.size());
        motif_of.push_back(m);
        const Vec first = position(topology.motif_first[m]);
        const Vec last = position(topology.motif_last[m]);
        directions.push_back(unit({last[0] - first[0], last[1] - first[1], last[2] - first[2]}));
    }
    const auto n = static_cast<std::uint32_t>(motif_of.size());
    o_motifs_ = n;

    // O-O neighbours, at most two per motif.
    std::vector<std::array<std::uint32_t, 2>> neighbours(n, {kNone, kNone});
    std::vector<Edge> edges;
    for (const auto& [a, b] : frame.graph.edges) {
        if (a >= motifs || b >= motifs) {
            throw std::invalid_argument("a frame's graph has an edge to a motif beyond the topology");
        }
        if (z[a] == 0 || z[b] == 0) {
            continue;
        }
        const std::uint32_t i = index[a];
        const std::uint32_t j = index[b];
        for (const auto& [from, to] : {std::pair{i, j}, std::pair{j, i}}) {
            std::array<std::uint32_t, 2>& slots = neighbours[from];
            if (slots[1] != kNone) {
                throw std::invalid_argument("a frame's graph gives a motif more than two partners");
            }
            slots[slots[0] == kNone ? 0 : 1] = to;
        }
        edges.push_back({i, j, 0});
    }

    // Components, each found from its first member, so that they come in the order of their first members.
    std::vector<std::uint32_t> label(n, kNone);
    std::vector<std::uint32_t> stack;
    for (std::uint32_t first = 0; first < n; ++first) {
        if (label[first] != kNone) {
            continue;
        }
        const auto c = static_cast<std::uint32_t>(components_.size());
        OComponent& component = components_.emplace_back();
        label[first] = c;
        stack.assign(1, first);
        while (!stack.empty()) {
            const std::uint32_t i = stack.back();
            stack.pop_back();
            component.members.push_back(motif_of[i]);
            for (const std::uint32_t j : neighbours[i]) {
                if (j != kNone && label[j] == kNone) {
                    label[j] = c;
                    stack.push_back(j);
                }
            }
        }
        std::sort(component.members.begin(), component.members.end());
    }
    for (Edge& edge : edges) {
        edge.c = label[edge.i];
        ++components_[edge.c].edges;
    }
    std::vector<std::uint32_t> chains;
    for (OComponent& component : components_) {
        chains.clear();
        for (const std::uint32_t m : component.members) {
            chains.push_back(topology.motif_chain[m]);
        }
        std::sort(chains.begin(), chains.end());
        component.chains = static_cast<std::size_t>(std::unique(chains.begin(), chains.end()) - chains.begin());
    }

    // Pbar2, then its null: the largest of the shuffles' values per component.
    std::vector<std::uint32_t> dealt(n);
    std::iota(dealt.begin(), dealt.end(), 0U);
    std::vector<double> means;
    mean_p2(edges, directions, dealt, components_, means);
    for (std::size_t c = 0; c < components_.size(); ++c) {
        components_[c].pbar2 = means[c];
    }
    for (std::size_t k = 0; k < shuffles && !edges.empty(); ++k) {
        deal(dealt, seed, k);
        mean_p2(edges, directions, dealt, components_, means);
        for (std::size_t c = 0; c < components_.size(); ++c) {
            OComponent& component = components_[c];
            if (component.edges > 0 && !(component.null_max >= means[c])) {  // NaN until the first shuffle
                component.null_max = means[c];
            }
        }
    }
    std::stable_sort(components_.begin(), components_.end(),
                     [](const OComponent& x, const OComponent& y) { return x.size() > y.size(); });
}

}  // namespace mnemo::analysis

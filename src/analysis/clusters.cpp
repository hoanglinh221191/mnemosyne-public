#include "analysis/clusters.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <stdexcept>
#include <utility>

#include "analysis/order.hpp"
#include "analysis/shuffle.hpp"
#include "core/box.hpp"

namespace mnemo::analysis {
namespace {

using Vec = std::array<double, 3>;

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr std::uint32_t kNone = std::numeric_limits<std::uint32_t>::max();

double dot(const Vec& a, const Vec& b) noexcept { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

Vec unit(const Vec& v) noexcept {
    const double length = std::sqrt(dot(v, v));
    return length > 0.0 ? Vec{v[0] / length, v[1] / length, v[2] / length} : Vec{0.0, 0.0, 0.0};
}

// Union-find with union by size and path halving.
class DisjointSets {
public:
    explicit DisjointSets(std::size_t count) : parent_(count), size_(count, 1) {
        std::iota(parent_.begin(), parent_.end(), 0U);
    }

    std::uint32_t find(std::uint32_t x) noexcept {
        while (parent_[x] != x) {
            parent_[x] = parent_[parent_[x]];
            x = parent_[x];
        }
        return x;
    }

    void join(std::uint32_t a, std::uint32_t b) noexcept {
        a = find(a);
        b = find(b);
        if (a == b) {
            return;
        }
        if (size_[a] < size_[b]) {
            std::swap(a, b);
        }
        parent_[b] = a;
        size_[a] += size_[b];
    }

    [[nodiscard]] std::uint32_t size(std::uint32_t root) const noexcept { return size_[root]; }

private:
    std::vector<std::uint32_t> parent_;
    std::vector<std::uint32_t> size_;
};

// Calls found(a, b, d) for every pair a < b of `points` closer than `range` (minimum image), d from a to b: by a
// cell list when every axis holds at least three cells wider than `range`, by every pair otherwise.
template <class Found>
void for_close_pairs(const std::vector<Vec>& points, const core::Box& box, double range, Found&& found) {
    if (!(range > 0.0)) {
        return;
    }
    const auto n = static_cast<std::uint32_t>(points.size());
    const double range2 = range * range;
    const auto test = [&](std::uint32_t a, std::uint32_t b) {
        const Vec d{core::minimum_image(points[b][0] - points[a][0], box.lx, box.inv_lx),
                    core::minimum_image(points[b][1] - points[a][1], box.ly, box.inv_ly),
                    core::minimum_image(points[b][2] - points[a][2], box.lz, box.inv_lz)};
        if (dot(d, d) < range2) {
            found(a, b, d);
        }
    };
    // Cells a little wider than the range, so that rounding cannot put a close pair two cells apart, and no more
    // than about two points per cell: finer cells would only add empty ones.
    const Vec edge{box.lx, box.ly, box.lz};
    const Vec inverse{box.inv_lx, box.inv_ly, box.inv_lz};
    const double limit = std::max(3.0, std::ceil(std::cbrt(2.0 * static_cast<double>(n))));
    std::array<std::size_t, 3> cells{};
    bool use_cells = true;
    for (std::size_t axis = 0; axis < 3; ++axis) {
        cells[axis] = static_cast<std::size_t>(std::min(limit, std::floor(edge[axis] / (range * (1.0 + 1e-9)))));
        use_cells = use_cells && cells[axis] >= 3;
    }
    if (!use_cells) {
        for (std::uint32_t a = 0; a < n; ++a) {
            for (std::uint32_t b = a + 1; b < n; ++b) {
                test(a, b);
            }
        }
        return;
    }
    std::vector<std::array<std::size_t, 3>> where(n);
    std::vector<std::size_t> index(n);
    std::vector<std::uint32_t> start(cells[0] * cells[1] * cells[2] + 1, 0);
    for (std::uint32_t a = 0; a < n; ++a) {
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const double scaled = points[a][axis] * inverse[axis];
            const double wrapped = scaled - std::floor(scaled);  // in [0, 1], 1 only by rounding
            where[a][axis] = std::min(cells[axis] - 1, static_cast<std::size_t>(wrapped * static_cast<double>(cells[axis])));
        }
        index[a] = (where[a][0] * cells[1] + where[a][1]) * cells[2] + where[a][2];
        ++start[index[a] + 1];
    }
    std::partial_sum(start.begin(), start.end(), start.begin());
    std::vector<std::uint32_t> sorted(n);
    std::vector<std::uint32_t> next(start.begin(), start.end() - 1);
    for (std::uint32_t a = 0; a < n; ++a) {
        sorted[next[index[a]]++] = a;
    }
    // With three or more cells per axis the 27 cells around a cell are distinct, so each pair is met once from a.
    for (std::uint32_t a = 0; a < n; ++a) {
        for (std::size_t ox = 0; ox < 3; ++ox) {
            for (std::size_t oy = 0; oy < 3; ++oy) {
                for (std::size_t oz = 0; oz < 3; ++oz) {
                    const std::size_t cx = (where[a][0] + cells[0] - 1 + ox) % cells[0];
                    const std::size_t cy = (where[a][1] + cells[1] - 1 + oy) % cells[1];
                    const std::size_t cz = (where[a][2] + cells[2] - 1 + oz) % cells[2];
                    const std::size_t cell = (cx * cells[1] + cy) * cells[2] + cz;
                    for (std::uint32_t k = start[cell]; k < start[cell + 1]; ++k) {
                        if (sorted[k] > a) {
                            test(a, sorted[k]);
                        }
                    }
                }
            }
        }
    }
}

// The smallest of the sorted values at or above `percent` % of them: the value of rank ceil(percent n / 100).
double at_rank(const std::vector<double>& sorted, std::size_t percent) {
    const std::size_t rank = std::max<std::size_t>(1, (percent * sorted.size() + 99) / 100);
    return sorted[rank - 1];
}

}  // namespace

AlignedClusters::AlignedClusters(const model::Topology& topology, const io::Frame& frame, const ClusterParams& params)
    : cos_angle_(std::cos(params.angle * std::numbers::pi / 180.0)) {
    if (frame.box[3] != 0.0 || frame.box[4] != 0.0 || frame.box[5] != 0.0) {
        throw std::invalid_argument("aligned clusters need an orthorhombic box, and this frame's box is tilted");
    }
    const auto motifs = static_cast<std::uint32_t>(topology.motif_count());
    if (frame.has_graph && frame.graph.z.size() != motifs) {
        throw std::invalid_argument("a frame's graph does not have the topology's motif count");
    }
    const core::Box box = core::Box::orthorhombic(frame.box[0], frame.box[1], frame.box[2]);
    const auto position = [&frame](std::size_t bead) {
        return Vec{frame.position(0, bead), frame.position(1, bead), frame.position(2, bead)};
    };
    std::vector<std::uint32_t> motif_of;  // the motif of each O motif
    std::vector<Vec> stickers;
    for (std::uint32_t m = 0; frame.has_graph && m < motifs; ++m) {
        if (frame.graph.z[m] == 0) {
            continue;
        }
        motif_of.push_back(m);
        stickers.push_back(position(topology.motif_sticker[m]));
        const Vec first = position(topology.motif_first[m]);
        const Vec last = position(topology.motif_last[m]);
        directions_.push_back(unit({last[0] - first[0], last[1] - first[1], last[2] - first[2]}));
    }
    for_close_pairs(stickers, box, params.contact,
                    [this](std::uint32_t a, std::uint32_t b, const Vec& d) { pairs_.push_back({a, b, d}); });
    std::sort(pairs_.begin(), pairs_.end(),
              [](const Pair& x, const Pair& y) { return x.a != y.a ? x.a < y.a : x.b < y.b; });

    // Components of the aligned contacts, in the order of their first member.
    const auto n = static_cast<std::uint32_t>(directions_.size());
    DisjointSets sets(n);
    std::vector<std::vector<std::pair<std::uint32_t, Vec>>> contacts(n);  // neighbour, and the separation to it
    for (const Pair& pair : pairs_) {
        if (std::abs(dot(directions_[pair.a], directions_[pair.b])) >= cos_angle_) {
            sets.join(pair.a, pair.b);
            contacts[pair.a].push_back({pair.b, pair.d});
            contacts[pair.b].push_back({pair.a, {-pair.d[0], -pair.d[1], -pair.d[2]}});
        }
    }
    std::vector<std::uint32_t> label(n);  // the cluster of each O motif
    std::vector<std::uint32_t> of_root(n, kNone);
    std::vector<std::array<double, 6>> q;
    for (std::uint32_t i = 0; i < n; ++i) {
        const std::uint32_t root = sets.find(i);
        if (of_root[root] == kNone) {
            of_root[root] = static_cast<std::uint32_t>(clusters_.size());
            clusters_.emplace_back();
            q.emplace_back();
        }
        label[i] = of_root[root];
        clusters_[label[i]].members.push_back(motif_of[i]);
        add_order(q[label[i]], directions_[i]);
    }
    std::vector<std::uint32_t> cluster_of_motif(motifs, kNone);
    for (std::uint32_t i = 0; i < n; ++i) {
        cluster_of_motif[motif_of[i]] = label[i];
    }
    for (std::size_t k = 0; frame.has_graph && k < frame.graph.edges.size(); ++k) {
        const auto& [a, b] = frame.graph.edges[k];
        if (cluster_of_motif[a] != kNone && cluster_of_motif[a] == cluster_of_motif[b]) {
            ++clusters_[cluster_of_motif[a]].bonds;
        }
    }
    std::vector<std::uint32_t> chains;
    for (std::size_t c = 0; c < clusters_.size(); ++c) {
        AlignedCluster& cluster = clusters_[c];
        cluster.lambda = lambda_of_sum(q[c], cluster.size());
        chains.clear();
        for (const std::uint32_t m : cluster.members) {
            chains.push_back(topology.motif_chain[m]);
        }
        std::sort(chains.begin(), chains.end());
        cluster.chains = static_cast<std::size_t>(std::unique(chains.begin(), chains.end()) - chains.begin());
    }

    // Wrapping: each cluster unwrapped along its contacts from its first member. A contact that leads back to a
    // motif already placed, but more than half a box length from where it was placed, closes a loop around the
    // box; any loop that winds around it is a sum of such ones, so the result does not depend on the walk.
    const Vec edge{box.lx, box.ly, box.lz};
    std::vector<Vec> unwrapped(n);
    std::vector<std::uint8_t> placed(n, 0);
    std::vector<std::uint32_t> queue;
    for (std::uint32_t first = 0; first < n; ++first) {
        if (placed[first] != 0) {
            continue;
        }
        placed[first] = 1;
        unwrapped[first] = stickers[first];
        queue.assign(1, first);
        std::uint8_t wraps = 0;
        for (std::size_t head = 0; head < queue.size(); ++head) {
            const std::uint32_t i = queue[head];
            for (const auto& [j, d] : contacts[i]) {
                const Vec u{unwrapped[i][0] + d[0], unwrapped[i][1] + d[1], unwrapped[i][2] + d[2]};
                if (placed[j] == 0) {
                    placed[j] = 1;
                    unwrapped[j] = u;
                    queue.push_back(j);
                    continue;
                }
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    if (std::abs(u[axis] - unwrapped[j][axis]) > 0.5 * edge[axis]) {
                        wraps = static_cast<std::uint8_t>(wraps | (1U << axis));
                    }
                }
            }
        }
        clusters_[label[first]].wraps = wraps;
    }
    std::stable_sort(clusters_.begin(), clusters_.end(),
                     [](const AlignedCluster& x, const AlignedCluster& y) { return x.size() > y.size(); });
}

ShuffleNull AlignedClusters::shuffled(std::size_t shuffles, std::uint64_t seed, std::size_t min_size,
                                      double min_lambda) const {
    ShuffleNull null;
    null.shuffles = shuffles;
    if (shuffles == 0) {
        null.mean_largest = null.q95 = null.q99 = null.qualifying = kNan;
        return null;
    }
    const auto n = static_cast<std::uint32_t>(directions_.size());
    std::vector<double> largest;
    largest.reserve(shuffles);
    std::vector<std::uint32_t> dealt(n);  // O motif i carries the direction of O motif dealt[i]
    std::vector<std::array<double, 6>> q;
    std::size_t qualifying = 0;
    for (std::size_t k = 0; k < shuffles; ++k) {
        deal(dealt, seed, k);
        DisjointSets sets(n);
        for (const Pair& pair : pairs_) {
            if (std::abs(dot(directions_[dealt[pair.a]], directions_[dealt[pair.b]])) >= cos_angle_) {
                sets.join(pair.a, pair.b);
            }
        }
        std::uint32_t biggest = 0;
        for (std::uint32_t i = 0; i < n; ++i) {
            if (sets.find(i) == i) {
                biggest = std::max(biggest, sets.size(i));
            }
        }
        largest.push_back(static_cast<double>(biggest));
        if (min_size > 0 && biggest >= min_size) {
            q.assign(n, {});
            for (std::uint32_t i = 0; i < n; ++i) {
                add_order(q[sets.find(i)], directions_[dealt[i]]);
            }
            for (std::uint32_t i = 0; i < n; ++i) {
                if (sets.find(i) == i && sets.size(i) >= min_size && lambda_of_sum(q[i], sets.size(i)) >= min_lambda) {
                    ++qualifying;
                    break;
                }
            }
        }
    }
    null.mean_largest = std::accumulate(largest.begin(), largest.end(), 0.0) / static_cast<double>(shuffles);
    std::sort(largest.begin(), largest.end());
    null.q95 = at_rank(largest, 95);
    null.q99 = at_rank(largest, 99);
    null.qualifying = min_size > 0 ? static_cast<double>(qualifying) / static_cast<double>(shuffles) : kNan;
    return null;
}

}  // namespace mnemo::analysis

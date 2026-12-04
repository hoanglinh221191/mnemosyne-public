#include "analysis/order.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include "core/box.hpp"
#include "stickers/graph.hpp"

namespace mnemo::analysis {
namespace {

using Vec = std::array<double, 3>;

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

double dot(const Vec& a, const Vec& b) noexcept { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

Vec unit(const Vec& v) noexcept {
    const double length = std::sqrt(dot(v, v));
    return length > 0.0 ? Vec{v[0] / length, v[1] / length, v[2] / length} : Vec{0.0, 0.0, 0.0};
}

}  // namespace

void add_order(std::array<double, 6>& q, const Vec& t) noexcept {
    q[0] += t[0] * t[0] - 1.0 / 3.0;
    q[1] += t[1] * t[1] - 1.0 / 3.0;
    q[2] += t[2] * t[2] - 1.0 / 3.0;
    q[3] += t[0] * t[1];
    q[4] += t[0] * t[2];
    q[5] += t[1] * t[2];
}

double lambda_of_sum(std::array<double, 6> q, std::size_t n) noexcept {
    for (double& value : q) {
        value /= static_cast<double>(n);
    }
    return largest_eigenvalue(q);
}

double largest_eigenvalue(const std::array<double, 6>& m) noexcept {
    // The trigonometric solution for symmetric 3x3 matrices (O. K. Smith 1961).
    const double off = m[3] * m[3] + m[4] * m[4] + m[5] * m[5];
    const double mean = (m[0] + m[1] + m[2]) / 3.0;
    const double dx = m[0] - mean;
    const double dy = m[1] - mean;
    const double dz = m[2] - mean;
    const double p2 = dx * dx + dy * dy + dz * dz + 2.0 * off;
    if (!(p2 > 0.0)) {
        return mean;  // a multiple of the identity
    }
    const double p = std::sqrt(p2 / 6.0);
    const double bxx = dx / p;
    const double byy = dy / p;
    const double bzz = dz / p;
    const double bxy = m[3] / p;
    const double bxz = m[4] / p;
    const double byz = m[5] / p;
    const double det =
        bxx * (byy * bzz - byz * byz) - bxy * (bxy * bzz - byz * bxz) + bxz * (bxy * byz - byy * bxz);
    const double angle = std::acos(std::clamp(det / 2.0, -1.0, 1.0)) / 3.0;
    return mean + 2.0 * p * std::cos(angle);
}

double IsotropicBaseline::operator()(std::size_t n) {
    if (n == 0) {
        return kNan;
    }
    if (cache_.size() <= n) {
        cache_.resize(n + 1, kNan);
    }
    if (!std::isnan(cache_[n])) {
        return cache_[n];
    }
    constexpr int kSamples = 1000;
    rng::Pcg32 random(n, 0x51A7U);
    double sum = 0.0;
    for (int sample = 0; sample < kSamples; ++sample) {
        std::array<double, 6> q{};
        for (std::size_t k = 0; k < n; ++k) {
            const double cos_theta = 2.0 * random.next_unit() - 1.0;
            const double phi = 2.0 * std::numbers::pi * random.next_unit();
            const double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));
            add_order(q, {sin_theta * std::cos(phi), sin_theta * std::sin(phi), cos_theta});
        }
        sum += lambda_of_sum(q, n);
    }
    cache_[n] = sum / kSamples;
    return cache_[n];
}

OrderRow order_of_frame(const model::Topology& topology, const io::Frame& frame, double radius,
                        IsotropicBaseline& baseline, LadderLengths* lengths) {
    const auto motifs = static_cast<std::uint32_t>(topology.motif_count());
    // A run without stickers stores no graph: every motif is D and there are no edges.
    const io::GraphSnapshot no_graph{std::vector<std::uint8_t>(motifs, 0), {}};
    const io::GraphSnapshot& graph = frame.has_graph ? frame.graph : no_graph;
    if (graph.z.size() != motifs) {
        throw std::invalid_argument("a frame's graph does not have the topology's motif count");
    }
    const std::vector<std::uint8_t>& z = graph.z;
    OrderRow row;
    row.step = frame.step;
    row.time = frame.time;

    std::vector<std::array<std::uint32_t, 2>> partners(motifs, {stickers::kNoMotif, stickers::kNoMotif});
    for (const auto& [a, b] : graph.edges) {
        partners[a][partners[a][0] == stickers::kNoMotif ? 0 : 1] = b;
        partners[b][partners[b][0] == stickers::kNoMotif ? 0 : 1] = a;
        row.oo_edges += z[a] != 0 && z[b] != 0 ? 1 : 0;
    }
    const auto is_o = [&z](std::uint32_t m) { return m != stickers::kNoMotif && z[m] != 0; };
    const auto o_degree = [&](std::uint32_t a) { return (is_o(partners[a][0]) ? 1U : 0U) + (is_o(partners[a][1]) ? 1U : 0U); };
    const core::Box box = core::Box::orthorhombic(frame.box[0], frame.box[1], frame.box[2]);
    const auto position = [&frame](std::size_t bead) {
        return Vec{frame.position(0, bead), frame.position(1, bead), frame.position(2, bead)};
    };
    const auto separation = [&](std::uint32_t from, std::uint32_t to) {  // sticker to sticker, minimum image
        const Vec a = position(topology.motif_sticker[from]);
        const Vec b = position(topology.motif_sticker[to]);
        return Vec{core::minimum_image(b[0] - a[0], box.lx, box.inv_lx),
                   core::minimum_image(b[1] - a[1], box.ly, box.inv_ly),
                   core::minimum_image(b[2] - a[2], box.lz, box.inv_lz)};
    };

    // Ladders: walk the O-O paths from their ends, then the rings that remain.
    std::vector<std::uint8_t> seen(motifs, 0);
    const auto walk = [&](std::uint32_t start) {
        std::vector<std::uint32_t> path{start};
        seen[start] = 1;
        std::uint32_t previous = stickers::kNoMotif;
        std::uint32_t current = start;
        while (true) {
            std::uint32_t next = stickers::kNoMotif;
            for (const std::uint32_t p : partners[current]) {
                if (is_o(p) && p != previous && !seen[p]) {
                    next = p;
                }
            }
            if (next == stickers::kNoMotif) {
                return path;
            }
            seen[next] = 1;
            path.push_back(next);
            previous = current;
            current = next;
        }
    };
    const auto count_length = [](std::vector<std::size_t>& counts, std::size_t n) {
        if (counts.size() <= n) {
            counts.resize(n + 1, 0);
        }
        ++counts[n];
    };
    std::size_t length_sum = 0;
    std::size_t chain_sum = 0;
    std::size_t interior = 0;
    double straightness = 0.0;
    for (std::uint32_t a = 0; a < motifs; ++a) {
        if (!is_o(a) || seen[a] || o_degree(a) > 1) {
            continue;
        }
        const std::vector<std::uint32_t> path = walk(a);
        const std::size_t n = path.size();
        if (lengths != nullptr) {
            count_length(lengths->open, n);
        }
        if (n == 1) {
            ++row.singlets;
            continue;
        }
        ++row.ladders;
        length_sum += n;
        row.max_length = std::max(row.max_length, n);
        std::vector<std::uint32_t> chains;
        for (const std::uint32_t m : path) {
            chains.push_back(topology.motif_chain[m]);
        }
        std::sort(chains.begin(), chains.end());
        chain_sum += static_cast<std::size_t>(std::unique(chains.begin(), chains.end()) - chains.begin());
        for (std::size_t i = 1; i + 1 < n; ++i) {
            straightness -= dot(unit(separation(path[i], path[i - 1])), unit(separation(path[i], path[i + 1])));
            ++interior;
        }
        for (const auto& [end, inside] : {std::pair{path.front(), path[1]}, std::pair{path.back(), path[n - 2]}}) {
            const std::uint32_t other = partners[end][0] == inside ? partners[end][1] : partners[end][0];
            ++(other == stickers::kNoMotif ? row.free_ends : row.blocked_ends);
        }
    }
    for (std::uint32_t a = 0; a < motifs; ++a) {
        if (is_o(a) && !seen[a]) {
            const std::vector<std::uint32_t> ring = walk(a);
            ++row.rings;
            if (lengths != nullptr) {
                count_length(lengths->rings, ring.size());
            }
        }
    }
    row.mean_length = row.ladders > 0 ? static_cast<double>(length_sum) / static_cast<double>(row.ladders) : 0.0;
    row.chains_per_ladder =
        row.ladders > 0 ? static_cast<double>(chain_sum) / static_cast<double>(row.ladders) : 0.0;
    row.straightness = interior > 0 ? straightness / static_cast<double>(interior) : kNan;

    // Q over every motif, over all O motifs, and around each O motif within `radius`.
    std::vector<std::uint32_t> ordered;
    std::vector<Vec> directions;
    std::array<double, 6> all{};
    for (std::uint32_t a = 0; a < motifs; ++a) {
        const Vec first = position(topology.motif_first[a]);
        const Vec last = position(topology.motif_last[a]);
        const Vec t = unit({last[0] - first[0], last[1] - first[1], last[2] - first[2]});
        add_order(all, t);
        if (z[a] != 0) {
            ordered.push_back(a);
            directions.push_back(t);
        }
    }
    row.lambda_all = motifs > 0 ? lambda_of_sum(all, motifs) : kNan;
    row.lambda_all_baseline = baseline(motifs);
    row.o_motifs = ordered.size();
    row.s = motifs > 0 ? static_cast<double>(ordered.size()) / static_cast<double>(motifs) : 0.0;
    if (ordered.empty()) {
        row.lambda_global = row.lambda_global_baseline = row.lambda_local = row.lambda_local_baseline = kNan;
        return row;
    }
    std::array<double, 6> global{};
    for (const Vec& t : directions) {
        add_order(global, t);
    }
    row.lambda_global = lambda_of_sum(global, ordered.size());
    row.lambda_global_baseline = baseline(ordered.size());
    const double radius2 = radius * radius;
    for (std::size_t i = 0; i < ordered.size(); ++i) {
        std::array<double, 6> local{};
        std::size_t count = 0;
        for (std::size_t j = 0; j < ordered.size(); ++j) {
            const Vec d = separation(ordered[i], ordered[j]);
            if (j == i || dot(d, d) < radius2) {
                add_order(local, directions[j]);
                ++count;
            }
        }
        row.lambda_local += lambda_of_sum(local, count);
        row.lambda_local_baseline += baseline(count);
        row.local_o_count += static_cast<double>(count);
    }
    const auto n = static_cast<double>(ordered.size());
    row.lambda_local /= n;
    row.lambda_local_baseline /= n;
    row.local_o_count /= n;
    return row;
}

}  // namespace mnemo::analysis

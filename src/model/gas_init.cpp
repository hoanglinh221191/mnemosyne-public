#include "model/gas_init.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "rng/pcg32.hpp"

namespace mnemo::model {
namespace {

using Vec = std::array<double, 3>;

constexpr std::uint64_t kGasStream = 0x67617320696e6974ULL;  // "gas init"
constexpr double kBond = 0.97;
constexpr double kClosest = 0.9;
constexpr double kTurnBack = -0.3;  // lowest cosine between a new bond and the one before it
constexpr int kTriesPerBead = 2000;
constexpr int kTriesPerChain = 200;

Vec random_unit_vector(rng::Pcg32& random) {
    const double cos_theta = 2.0 * random.next_unit() - 1.0;
    const double phi = 2.0 * std::numbers::pi * random.next_unit();
    const double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));
    return {sin_theta * std::cos(phi), sin_theta * std::sin(phi), cos_theta};
}

// The beads placed so far, binned on a periodic grid of cells at least kClosest wide, so a candidate is
// checked against the 27 cells around it. Fewer than 3 cells per edge would visit a cell twice, so such a
// box gets one cell. The grid is capped at max(27, 2N) cells like the neighbour list's.
class PlacedBeads {
public:
    PlacedBeads(const core::State& state, double edge) : state_(state), edge_(edge), cell_of_(state.size()) {
        const auto cap = static_cast<double>(std::max<std::size_t>(27, 2 * state.size()));
        auto per_edge = static_cast<std::size_t>(std::min(edge / kClosest, std::cbrt(cap)));
        per_edge_ = per_edge < 3 ? 1 : per_edge;
        inverse_cell_ = static_cast<double>(per_edge_) / edge;
        cells_.resize(per_edge_ * per_edge_ * per_edge_);
    }

    // No placed bead other than `skip` lies closer than kClosest to p, by the minimum image.
    [[nodiscard]] bool clear(const Vec& p, std::size_t skip) const {
        const core::Box& box = state_.box;
        const std::array<std::size_t, 3> home{axis_cell(p[0]), axis_cell(p[1]), axis_cell(p[2])};
        const std::size_t reach = per_edge_ == 1 ? 0 : 1;
        for (std::size_t i = 0; i <= 2 * reach; ++i) {
            for (std::size_t j = 0; j <= 2 * reach; ++j) {
                for (std::size_t k = 0; k <= 2 * reach; ++k) {
                    const std::size_t cell = flat((home[0] + per_edge_ + i - reach) % per_edge_,
                                                  (home[1] + per_edge_ + j - reach) % per_edge_,
                                                  (home[2] + per_edge_ + k - reach) % per_edge_);
                    for (const std::uint32_t other : cells_[cell]) {
                        if (other == skip) {
                            continue;
                        }
                        const double dx = core::minimum_image(p[0] - state_.x[other], box.lx, box.inv_lx);
                        const double dy = core::minimum_image(p[1] - state_.y[other], box.ly, box.inv_ly);
                        const double dz = core::minimum_image(p[2] - state_.z[other], box.lz, box.inv_lz);
                        if (dx * dx + dy * dy + dz * dz < kClosest * kClosest) {
                            return false;
                        }
                    }
                }
            }
        }
        return true;
    }

    void add(std::size_t bead) {
        const std::size_t cell =
            flat(axis_cell(state_.x[bead]), axis_cell(state_.y[bead]), axis_cell(state_.z[bead]));
        cell_of_[bead] = cell;
        cells_[cell].push_back(static_cast<std::uint32_t>(bead));
    }

    // Takes out beads [first, end), the last ones added: in each cell they sit at the back.
    void remove(std::size_t first, std::size_t end) {
        for (std::size_t bead = end; bead > first; --bead) {
            cells_[cell_of_[bead - 1]].pop_back();
        }
    }

private:
    [[nodiscard]] std::size_t axis_cell(double coordinate) const {
        const double wrapped = coordinate - edge_ * std::floor(coordinate / edge_);
        return std::min(static_cast<std::size_t>(wrapped * inverse_cell_), per_edge_ - 1);
    }
    [[nodiscard]] std::size_t flat(std::size_t i, std::size_t j, std::size_t k) const {
        return (i * per_edge_ + j) * per_edge_ + k;
    }

    const core::State& state_;
    double edge_;
    std::size_t per_edge_ = 1;
    double inverse_cell_ = 0.0;
    std::vector<std::vector<std::uint32_t>> cells_;
    std::vector<std::size_t> cell_of_;
};

}  // namespace

core::State make_gas_state(const Topology& topology, double density, std::uint64_t seed) {
    if (topology.bead_count() == 0 || !(density > 0.0) || !std::isfinite(density)) {
        throw std::invalid_argument("a gas start needs beads and a positive density");
    }
    core::State state;
    const double edge = std::cbrt(static_cast<double>(topology.bead_count()) / density);
    state.box = core::Box::cubic(edge);
    state.resize(topology.bead_count());
    rng::Pcg32 random(seed, kGasStream);
    PlacedBeads placed(state, edge);

    // Puts `bead` at a free spot: anywhere in the box for a chain's first bead, otherwise one bond from the
    // bead before it, without turning back past kTurnBack.
    const auto place = [&](std::size_t bead, std::size_t first) {
        for (int attempt = 0; attempt < kTriesPerBead; ++attempt) {
            Vec candidate{};
            if (bead == first) {
                candidate = {edge * random.next_unit(), edge * random.next_unit(), edge * random.next_unit()};
            } else {
                const Vec u = random_unit_vector(random);
                const Vec previous{state.x[bead - 1], state.y[bead - 1], state.z[bead - 1]};
                if (bead >= first + 2) {
                    const double cosine = (u[0] * (previous[0] - state.x[bead - 2]) +
                                           u[1] * (previous[1] - state.y[bead - 2]) +
                                           u[2] * (previous[2] - state.z[bead - 2])) /
                                          kBond;
                    if (cosine < kTurnBack) {
                        continue;
                    }
                }
                candidate = {previous[0] + kBond * u[0], previous[1] + kBond * u[1], previous[2] + kBond * u[2]};
            }
            if (placed.clear(candidate, bead == first ? bead : bead - 1)) {
                state.x[bead] = candidate[0];
                state.y[bead] = candidate[1];
                state.z[bead] = candidate[2];
                return true;
            }
        }
        return false;
    };

    for (std::size_t chain = 0; chain < topology.chain_count; ++chain) {
        const std::size_t first = topology.chain_begin[chain];
        const std::size_t last = topology.chain_begin[chain + 1];
        std::size_t next = first;  // beads [first, next) of the chain are placed
        for (int chain_try = 0; chain_try < kTriesPerChain && next < last; ++chain_try) {
            placed.remove(first, next);
            next = first;
            while (next < last && place(next, first)) {
                placed.add(next);
                ++next;
            }
        }
        if (next < last) {
            throw std::runtime_error(std::format(
                "the gas start found no room for chain {} at density {}; use the lattice start", chain, density));
        }
    }
    return state;
}

}  // namespace mnemo::model

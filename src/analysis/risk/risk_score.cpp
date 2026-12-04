#include "analysis/risk/risk_score.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>

#include "analysis/risk/rows_file.hpp"
#include "stats/calibration.hpp"
#include "stats/poisson_strata.hpp"

namespace mnemo::analysis::risk {
namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr std::size_t kModels = kScoreModels.size();
constexpr std::size_t kJ0 = 0;
constexpr std::size_t kJL = 1;
constexpr std::size_t kJR2 = 2;
constexpr std::size_t kJLR2 = 3;
constexpr std::size_t kJR = 4;
constexpr std::size_t kLrawBins = kLrawEdges.size() - 1;

enum Subset : std::size_t { kMain, kOneNoLoop, kOneLoop, kMulti, kStable, kExtrap, kSubsets };

// Fields of the per-replica sums of one subset: rows, events, sum mu_j, log-likelihood_j, events and sum mu_ML per
// age.
struct Layout {
    std::size_t ages = 0;
    [[nodiscard]] std::size_t width() const noexcept { return 2 + 2 * kModels + 2 * ages; }
    static constexpr std::size_t kN = 0;
    static constexpr std::size_t kO = 1;
    [[nodiscard]] static constexpr std::size_t e(std::size_t j) noexcept { return 2 + j; }
    [[nodiscard]] static constexpr std::size_t ll(std::size_t j) noexcept { return 2 + kModels + j; }
    [[nodiscard]] std::size_t o_age(std::size_t a) const noexcept { return 2 + 2 * kModels + a; }
    [[nodiscard]] std::size_t e_age(std::size_t a) const noexcept { return 2 + 2 * kModels + ages + a; }
};

struct EtaBins {
    std::vector<double> n;
    std::vector<double> es;
    std::vector<double> y;
    double sye = 0.0;
};

using Tab3 = std::array<double, 3>;  // rows, events, sum mu_ML

struct ReplicaStats {
    std::array<std::vector<double>, kSubsets> sums;
    std::array<EtaBins, 2> bins;  // main, stable
    // The main rows, for the exact slope and the re-fits.
    std::vector<std::uint8_t> age;
    std::vector<std::uint8_t> strat;
    std::vector<std::uint8_t> y;
    std::vector<double> ln_l;
    std::vector<double> ln_r2;
    std::vector<double> ln_r;
    std::vector<double> eta;
    std::vector<double> stable_eta;
    std::vector<std::uint8_t> stable_y;
    std::array<Tab3, kStrata> strata{};
    std::array<Tab3, kLrawBins> lbin{};
    std::array<Tab3, kLrawBins> lbin_ext{};
    std::map<std::string, std::uint64_t> cross;
    std::uint64_t rows_all = 0;
    std::uint64_t rows_rmin = 0;
    std::uint64_t rows_absent = 0;
    std::uint64_t events_absent = 0;
    std::uint64_t mismatch = 0;
};

Term parse_term(const std::string& name) {
    if (name == "lnL") {
        return Term::kLnL;
    }
    if (name == "lnR2") {
        return Term::kLnR2;
    }
    if (name == "lnR") {
        return Term::kLnR;
    }
    throw std::invalid_argument(std::format("coefficients: unknown term \"{}\"", name));
}

std::size_t lraw_bin(std::uint32_t lraw) noexcept {
    const auto it = std::upper_bound(kLrawEdges.begin(), kLrawEdges.end(), lraw);
    return static_cast<std::size_t>(it - kLrawEdges.begin()) - 1;  // kLrawBins and above: no bin
}

ReplicaStats replica_stats(const RowsInput& input, const LockedFits& fits, std::size_t w_index,
                           const ScoreParams& params, const Layout& layout) {
    ReplicaStats st;
    for (std::vector<double>& s : st.sums) {
        s.assign(layout.width(), 0.0);
    }
    std::array<std::array<double, kModels>, kSubsets> yeta{};  // sum y eta_j: LL_j = this - sum mu_j per replica
    for (EtaBins& b : st.bins) {
        b.n.assign(kEtaBins, 0.0);
        b.es.assign(kEtaBins, 0.0);
        b.y.assign(kEtaBins, 0.0);
    }
    std::size_t kw = 0;
    double w = 0.0;
    std::vector<std::size_t> age_of_window;
    const auto on_header = [&](const RowsHeader& header) {
        kw = header.weights.size();
        for (std::size_t k = 0; k < header.weights.size(); ++k) {
            if (weight_key(header.weights[k]) == fits.w_keys[w_index]) {
                kw = k;
                w = header.weights[k];
            }
        }
        if (kw == header.weights.size()) {
            throw std::invalid_argument(std::format("{}: no w {} among its rows", input.name, fits.w_keys[w_index]));
        }
        for (const double age : header.ages) {
            const auto it = std::find(fits.age_keys.begin(), fits.age_keys.end(), age_key(age));
            if (it == fits.age_keys.end()) {
                throw std::invalid_argument(std::format("{}: age {} has no locked fit", input.name, age_key(age)));
            }
            age_of_window.push_back(static_cast<std::size_t>(it - fits.age_keys.begin()));
        }
        st.mismatch = header.checks.mismatched_frames;
    };
    std::array<bool, kSubsets> in{};
    std::array<double, kModels> eta{};
    std::array<double, kModels> mu{};
    const auto on_frame = [&](FrameRows&& frame) {
        const std::size_t n = frame.rows.size();
        if (frame.window >= age_of_window.size()) {
            throw std::invalid_argument(std::format("{}: window {} beyond the ages", input.name, frame.window));
        }
        const std::size_t a = age_of_window[frame.window];
        const LockedCell& cell = fits.cells[w_index][a];
        const double inverse_w = 1.0 / w;
        for (std::size_t i = 0; i < n; ++i) {
            const RiskRow& row = frame.rows[i];
            ++st.rows_all;
            const double rf = frame.rf[kw * n + i];
            if (!(rf >= params.rmin)) {
                continue;
            }
            ++st.rows_rmin;
            const std::size_t k = row.stratum();
            if (k >= kStrata) {
                throw std::invalid_argument(std::format("{}: stratum {}", input.name, k));
            }
            if (!std::isfinite(cell.models[kJ0].alpha[k])) {
                ++st.rows_absent;
                st.events_absent += row.hit;
                continue;
            }
            const double ln_l = std::log(static_cast<double>(row.lraw) + inverse_w);
            const double ln_r2 = std::log(frame.r2[kw * n + i]);
            const double ln_r = std::log(rf);
            for (std::size_t j = 0; j < kModels; ++j) {
                const LockedModel& m = cell.models[j];
                double e = m.alpha[k];
                for (std::size_t t = 0; t < m.terms.size(); ++t) {
                    const double x = m.terms[t] == Term::kLnL ? ln_l : m.terms[t] == Term::kLnR2 ? ln_r2 : ln_r;
                    e += m.beta[t] * x;
                }
                eta[j] = e;
                mu[j] = std::exp(e);
            }
            const double y = row.hit;
            const bool main = static_cast<double>(row.lraw) <= cell.lraw_max;
            in[kMain] = main;
            in[kOneNoLoop] = main && row.nanc == 1 && row.loop == 0;
            in[kOneLoop] = main && row.nanc == 1 && row.loop != 0;
            in[kMulti] = main && row.nanc >= 2;
            in[kStable] = main && row.stable != 0;
            in[kExtrap] = !main;
            for (std::size_t s = 0; s < kSubsets; ++s) {
                if (!in[s]) {
                    continue;
                }
                double* f = st.sums[s].data();
                f[Layout::kN] += 1.0;
                f[Layout::kO] += y;
                for (std::size_t j = 0; j < kModels; ++j) {
                    f[Layout::e(j)] += mu[j];
                    yeta[s][j] += y * eta[j];
                }
                f[layout.o_age(a)] += y;
                f[layout.e_age(a)] += mu[kJL];
            }
            const double eta_ml = eta[kJL];
            for (std::size_t s = 0; s < 2; ++s) {
                if (!in[s == 0 ? kMain : kStable]) {
                    continue;
                }
                const double bin = std::floor((eta_ml - kEtaLow) / kEtaWidth);
                if (!(bin >= 0.0 && bin < static_cast<double>(kEtaBins))) {
                    throw std::runtime_error(std::format("{}: eta {} outside the bins [{}, {})", input.name, eta_ml,
                                                         kEtaLow, kEtaLow + kEtaWidth * static_cast<double>(kEtaBins)));
                }
                const auto b = static_cast<std::size_t>(bin);
                EtaBins& bins = st.bins[s];
                bins.n[b] += 1.0;
                bins.es[b] += eta_ml;
                bins.y[b] += y;
                bins.sye += y * eta_ml;
            }
            if (main) {
                st.age.push_back(static_cast<std::uint8_t>(a));
                st.strat.push_back(static_cast<std::uint8_t>(k));
                st.y.push_back(row.hit);
                st.ln_l.push_back(ln_l);
                st.ln_r2.push_back(ln_r2);
                st.ln_r.push_back(ln_r);
                st.eta.push_back(eta_ml);
                Tab3& t = st.strata[k];
                t[0] += 1.0;
                t[1] += y;
                t[2] += mu[kJL];
                if (row.hit != 0) {
                    ++st.cross[std::format("{}->{}", row.nanc, row.nanc_pre)];
                }
            }
            if (in[kStable]) {
                st.stable_eta.push_back(eta_ml);
                st.stable_y.push_back(row.hit);
            }
            if (const std::size_t lb = lraw_bin(row.lraw); lb < kLrawBins) {
                Tab3& t = main ? st.lbin[lb] : st.lbin_ext[lb];
                t[0] += 1.0;
                t[1] += y;
                t[2] += mu[kJL];
            }
        }
    };
    (void)read_rows_file(input.path, on_header, on_frame);
    for (std::size_t s = 0; s < kSubsets; ++s) {
        for (std::size_t j = 0; j < kModels; ++j) {
            st.sums[s][Layout::ll(j)] = yeta[s][j] - st.sums[s][Layout::e(j)];
        }
    }
    return st;
}

double slope_exact_or_nan(std::span<const double> eta, std::span<const std::uint8_t> y, exec::Executor& executor) {
    double events = 0.0;
    for (const std::uint8_t v : y) {
        events += v;
    }
    return events > 0.0 ? stats::slope_exact(eta, y, executor) : kNaN;
}

double slope_binned_or_nan(std::span<const double> n, std::span<const double> es, std::span<const double> y,
                           double sye) {
    double events = 0.0;
    for (const double v : y) {
        events += v;
    }
    return events > 0.0 ? stats::slope_binned(n, es, y, sye) : kNaN;
}

io::Json pair(const std::array<double, 2>& v) {
    io::Json out = io::Json::array();
    out.push(v[0]);
    out.push(v[1]);
    return out;
}

}  // namespace

LockedFits read_locked_fits(const io::Json& coef) {
    LockedFits fits;
    const io::Json& by_w = coef.at("fits");
    for (const auto& [w_key, by_age] : by_w.members()) {
        fits.w_keys.push_back(w_key);
        std::vector<std::string> ages;
        std::vector<LockedCell> cells;
        for (const auto& [age, entry] : by_age.members()) {
            ages.push_back(age);
            LockedCell cell;
            cell.lraw_max = entry.at("Lraw_max").number();
            const io::Json& models = entry.at("models");
            for (std::size_t j = 0; j < kModels; ++j) {
                const io::Json* m = models.find(kScoreModels[j]);
                if (m == nullptr) {
                    throw std::invalid_argument(
                        std::format("coefficients: w {} age {} has no model {}", w_key, age, kScoreModels[j]));
                }
                LockedModel& model = cell.models[j];
                for (const io::Json& v : m->at("alpha").items()) {
                    model.alpha.push_back(v.is_null() ? -std::numeric_limits<double>::infinity() : v.number());
                }
                model.beta = m->at("beta").numbers();
                for (const io::Json& t : m->at("terms").items()) {
                    model.terms.push_back(parse_term(t.string()));
                }
                if (model.alpha.size() != kStrata || model.beta.size() != model.terms.size()) {
                    throw std::invalid_argument(std::format("coefficients: w {} age {} model {}: {} intercepts, {} "
                                                            "slopes for {} terms",
                                                            w_key, age, kScoreModels[j], model.alpha.size(),
                                                            model.beta.size(), model.terms.size()));
                }
            }
            cells.push_back(std::move(cell));
        }
        if (fits.w_keys.size() == 1) {
            fits.age_keys = ages;
        } else if (ages != fits.age_keys) {
            throw std::invalid_argument(std::format("coefficients: w {} has other ages than w {}", w_key,
                                                    fits.w_keys.front()));
        }
        fits.cells.push_back(std::move(cells));
    }
    if (fits.w_keys.empty()) {
        throw std::invalid_argument("coefficients: no fit");
    }
    return fits;
}

std::vector<double> bootstrap_counts(std::span<const std::int64_t> indices, std::size_t nboot, std::size_t replicas) {
    if (indices.size() != nboot * replicas) {
        throw std::invalid_argument(std::format("bootstrap: {} indices for {} x {}", indices.size(), nboot, replicas));
    }
    std::vector<double> counts(nboot * replicas, 0.0);
    for (std::size_t b = 0; b < nboot; ++b) {
        for (std::size_t r = 0; r < replicas; ++r) {
            const std::int64_t v = indices[b * replicas + r];
            if (v < 0 || static_cast<std::uint64_t>(v) >= replicas) {
                throw std::invalid_argument(std::format("bootstrap: index {} outside [0, {})", v, replicas));
            }
            counts[b * replicas + static_cast<std::size_t>(v)] += 1.0;
        }
    }
    return counts;
}

std::array<double, 2> percentile_interval(std::vector<double> values) {
    if (values.empty() || std::any_of(values.begin(), values.end(), [](double v) { return std::isnan(v); })) {
        return {kNaN, kNaN};
    }
    const double lo = stats::quantile7(values, 0.025);
    const double hi = stats::quantile7(values, 0.975);  // already sorted
    return {lo, hi};
}

std::string t1_decision(const std::array<double, 2>& oe_ci, const std::array<double, 2>& b_ci,
                        const std::array<double, 2>& gain_ci, const ScoreParams& params) {
    const auto inside = [](const std::array<double, 2>& c, const std::array<double, 2>& band) {
        return band[0] <= c[0] && c[1] <= band[1];
    };
    const auto outside = [](const std::array<double, 2>& c, const std::array<double, 2>& band) {
        return c[1] < band[0] || c[0] > band[1];
    };
    if (inside(oe_ci, params.oe_band) && inside(b_ci, params.b_band) && gain_ci[0] > 0.0) {
        return "PASS";
    }
    if (outside(oe_ci, params.oe_band) || outside(b_ci, params.b_band)) {
        return "FAIL";
    }
    return "INCONCLUSIVE";
}

std::string t2_verdict(double events, const std::array<double, 2>& gain_ci, const ScoreParams& params) {
    if (events < static_cast<double>(params.min_events)) {
        return std::format("INCONCLUSIVE (fewer than {} events)", params.min_events);
    }
    if (gain_ci[0] > 0.0) {
        return "positive";
    }
    if (gain_ci[1] < 0.0) {
        return "negative";
    }
    return "not separated from 0";
}

io::Json score_system(const ScoreSystem& system, const LockedFits& fits, std::size_t w_index,
                      std::span<const double> counts, std::size_t nboot, const ScoreParams& params,
                      exec::Executor& executor, std::string* summary) {
    using io::Json;
    const std::size_t nrep = system.replicas.size();
    if (nrep == 0 || counts.size() != nboot * nrep) {
        throw std::invalid_argument(std::format("{}: {} replicas for bootstrap counts of {} x {}", system.name, nrep,
                                                nboot, nboot == 0 ? 0 : counts.size() / nboot));
    }
    const Layout layout{fits.age_keys.size()};
    const std::size_t width = layout.width();

    // Every replica on its own thread; the sums of each are in its row order.
    std::vector<ReplicaStats> reps(nrep);
    executor.for_each_dynamic(nrep, [&](std::size_t r, std::size_t) {
        reps[r] = replica_stats(system.replicas[r], fits, w_index, params, layout);
    });
    std::uint64_t mismatch = 0;
    for (const ReplicaStats& st : reps) {
        mismatch += st.mismatch;
    }
    if (mismatch != 0) {
        throw std::runtime_error(std::format("{}: {} frames differ from the event replay", system.name, mismatch));
    }

    // Point sums (replicas in order) and bootstrap sums counts @ per-replica sums.
    const auto point = [&](Subset s) {
        std::vector<double> out(width, 0.0);
        for (const ReplicaStats& st : reps) {
            for (std::size_t f = 0; f < width; ++f) {
                out[f] += st.sums[s][f];
            }
        }
        return out;
    };
    const auto boot = [&](Subset s) {
        std::vector<double> out(nboot * width, 0.0);
        for (std::size_t b = 0; b < nboot; ++b) {
            for (std::size_t r = 0; r < nrep; ++r) {
                const double c = counts[b * nrep + r];
                if (c == 0.0) {
                    continue;
                }
                for (std::size_t f = 0; f < width; ++f) {
                    out[b * width + f] += c * reps[r].sums[s][f];
                }
            }
        }
        return out;
    };
    std::array<std::vector<double>, kSubsets> pt;
    std::array<std::vector<double>, kSubsets> bt;
    for (std::size_t s = 0; s < kSubsets; ++s) {
        pt[s] = point(static_cast<Subset>(s));
        bt[s] = boot(static_cast<Subset>(s));
    }
    const auto gain_block = [&](Subset s, std::size_t i, std::size_t j) {
        const std::vector<double>& p = pt[s];
        const double g = (p[Layout::ll(i)] - p[Layout::ll(j)]) / p[Layout::kO];
        std::vector<double> v(nboot);
        for (std::size_t b = 0; b < nboot; ++b) {
            const double* q = bt[s].data() + b * width;
            v[b] = (q[Layout::ll(i)] - q[Layout::ll(j)]) / q[Layout::kO];
        }
        return std::pair<double, std::array<double, 2>>{g, percentile_interval(std::move(v))};
    };
    const auto oe_interval = [&](Subset s) {
        std::vector<double> v(nboot);
        for (std::size_t b = 0; b < nboot; ++b) {
            const double* q = bt[s].data() + b * width;
            v[b] = q[Layout::kO] / q[Layout::e(kJL)];
        }
        return percentile_interval(std::move(v));
    };

    // The calibration slope of every resample from the eta bins: only bins holding a row in some replica count.
    const auto boot_slopes = [&](std::size_t which) {
        std::vector<std::size_t> active;
        for (std::size_t j = 0; j < kEtaBins; ++j) {
            for (const ReplicaStats& st : reps) {
                if (st.bins[which].n[j] > 0.0) {
                    active.push_back(j);
                    break;
                }
            }
        }
        const std::size_t na = active.size();
        std::vector<double> n(nrep * na);
        std::vector<double> es(nrep * na);
        std::vector<double> y(nrep * na);
        for (std::size_t r = 0; r < nrep; ++r) {
            for (std::size_t q = 0; q < na; ++q) {
                n[r * na + q] = reps[r].bins[which].n[active[q]];
                es[r * na + q] = reps[r].bins[which].es[active[q]];
                y[r * na + q] = reps[r].bins[which].y[active[q]];
            }
        }
        std::vector<double> slopes(nboot);
        executor.for_each_dynamic(nboot, [&](std::size_t b, std::size_t) {
            std::vector<double> nb(na, 0.0);
            std::vector<double> eb(na, 0.0);
            std::vector<double> yb(na, 0.0);
            double sye = 0.0;
            for (std::size_t r = 0; r < nrep; ++r) {
                const double c = counts[b * nrep + r];
                if (c == 0.0) {
                    continue;
                }
                for (std::size_t q = 0; q < na; ++q) {
                    nb[q] += c * n[r * na + q];
                    eb[q] += c * es[r * na + q];
                    yb[q] += c * y[r * na + q];
                }
                sye += c * reps[r].bins[which].sye;
            }
            slopes[b] = slope_binned_or_nan(nb, eb, yb, sye);
        });
        return slopes;
    };

    const auto t1_block = [&](Subset s, std::size_t which, std::span<const double> eta, std::span<const std::uint8_t> y) {
        const std::vector<double>& p = pt[s];
        const double oe = p[Layout::kO] / p[Layout::e(kJL)];
        const std::array<double, 2> oe_ci = oe_interval(s);
        std::vector<double> nb(kEtaBins, 0.0);
        std::vector<double> eb(kEtaBins, 0.0);
        std::vector<double> yb(kEtaBins, 0.0);
        double sye = 0.0;
        for (const ReplicaStats& st : reps) {
            for (std::size_t j = 0; j < kEtaBins; ++j) {
                nb[j] += st.bins[which].n[j];
                eb[j] += st.bins[which].es[j];
                yb[j] += st.bins[which].y[j];
            }
            sye += st.bins[which].sye;
        }
        const double b_binned = slope_binned_or_nan(nb, eb, yb, sye);
        const double b_exact = slope_exact_or_nan(eta, y, executor);
        const std::array<double, 2> b_ci = percentile_interval(boot_slopes(which));
        const auto [gain, gain_ci] = gain_block(s, kJL, kJ0);
        const std::string decision = t1_decision(oe_ci, b_ci, gain_ci, params);
        Json oe_age = Json::array();
        Json events_age = Json::array();
        for (std::size_t a = 0; a < layout.ages; ++a) {
            oe_age.push(p[layout.o_age(a)] / p[layout.e_age(a)]);
            events_age.push(p[layout.o_age(a)]);
        }
        Json out = Json::object();
        out.set("rows", p[Layout::kN]);
        out.set("events", p[Layout::kO]);
        out.set("O_over_E", oe);
        out.set("O_over_E_CI", pair(oe_ci));
        out.set("b", b_exact);
        out.set("b_binned", b_binned);
        out.set("b_CI", pair(b_ci));
        out.set("gain_ML_M0", gain);
        out.set("gain_ML_M0_CI", pair(gain_ci));
        out.set("O_over_E_by_age", std::move(oe_age));
        out.set("events_by_age", std::move(events_age));
        out.set("decision", decision);
        return out;
    };

    // Pooled main and stable rows, replicas in order.
    std::size_t main_rows = 0;
    std::size_t stable_rows = 0;
    for (const ReplicaStats& st : reps) {
        main_rows += st.y.size();
        stable_rows += st.stable_y.size();
    }
    std::vector<std::uint8_t> age;
    std::vector<std::uint8_t> strat;
    std::vector<std::uint8_t> y;
    std::vector<double> ln_l;
    std::vector<double> ln_r2;
    std::vector<double> ln_r;
    std::vector<double> eta;
    std::vector<double> stable_eta;
    std::vector<std::uint8_t> stable_y;
    age.reserve(main_rows);
    strat.reserve(main_rows);
    y.reserve(main_rows);
    ln_l.reserve(main_rows);
    ln_r2.reserve(main_rows);
    ln_r.reserve(main_rows);
    eta.reserve(main_rows);
    stable_eta.reserve(stable_rows);
    stable_y.reserve(stable_rows);
    const auto append = [](auto& into, auto& from) {
        into.insert(into.end(), from.begin(), from.end());
        from = {};
    };
    for (ReplicaStats& st : reps) {
        append(age, st.age);
        append(strat, st.strat);
        append(y, st.y);
        append(ln_l, st.ln_l);
        append(ln_r2, st.ln_r2);
        append(ln_r, st.ln_r);
        append(eta, st.eta);
        append(stable_eta, st.stable_eta);
        append(stable_y, st.stable_y);
    }

    Json out = Json::object();
    {
        std::uint64_t rows_all = 0;
        std::uint64_t rows_rmin = 0;
        std::uint64_t rows_absent = 0;
        std::uint64_t events_absent = 0;
        for (const ReplicaStats& st : reps) {
            rows_all += st.rows_all;
            rows_rmin += st.rows_rmin;
            rows_absent += st.rows_absent;
            events_absent += st.events_absent;
        }
        Json extra = Json::object();
        extra.set("rows_all", rows_all);
        extra.set("rows_rmin", rows_rmin);
        extra.set("rows_absent_stratum", rows_absent);
        extra.set("events_absent_stratum", events_absent);
        extra.set("mismatch", mismatch);
        out.set("extra", std::move(extra));
    }
    Json t1 = t1_block(kMain, 0, eta, y);
    if (summary != nullptr) {
        *summary = std::format("rows {} events {} O/E {:.3f} [{:.3f}, {:.3f}] b {:.3f} [{:.3f}, {:.3f}] gain {:.4f} "
                               "[{:.4f}, {:.4f}] -> {}",
                               t1.at("rows").number(), t1.at("events").number(), t1.at("O_over_E").number(),
                               t1.at("O_over_E_CI").items()[0].number_or_nan(),
                               t1.at("O_over_E_CI").items()[1].number_or_nan(), t1.at("b").number_or_nan(),
                               t1.at("b_CI").items()[0].number_or_nan(), t1.at("b_CI").items()[1].number_or_nan(),
                               t1.at("gain_ML_M0").number_or_nan(), t1.at("gain_ML_M0_CI").items()[0].number_or_nan(),
                               t1.at("gain_ML_M0_CI").items()[1].number_or_nan(), t1.at("decision").string());
    }
    out.set("T1", std::move(t1));

    struct GainSpec {
        const char* label;
        std::size_t i;
        std::size_t j;
    };
    constexpr std::array<GainSpec, 4> kGains{{{"MR2-ML", kJR2, kJL}, {"ML+R2-ML", kJLR2, kJL}, {"MR2-MR", kJR2, kJR},
                                              {"ML-M0", kJL, kJ0}}};
    Json t2 = Json::object();
    constexpr std::array<std::pair<Subset, const char*>, 3> kGroups{
        {{kOneNoLoop, "one_noloop"}, {kOneLoop, "one_loop"}, {kMulti, "multi"}}};
    for (const auto& [subset, name] : kGroups) {
        const std::vector<double>& p = pt[subset];
        Json block = Json::object();
        block.set("rows", p[Layout::kN]);
        block.set("events", p[Layout::kO]);
        for (const GainSpec& g : kGains) {
            const auto [gain, ci] = gain_block(subset, g.i, g.j);
            Json item = Json::object();
            item.set("gain", gain);
            item.set("CI", pair(ci));
            item.set("verdict", t2_verdict(p[Layout::kO], ci, params));
            block.set(g.label, std::move(item));
        }
        block.set("O_over_E_ML", p[Layout::kO] / p[Layout::e(kJL)]);
        t2.set(name, std::move(block));
    }
    {
        Json all = Json::object();
        for (std::size_t g = 0; g < 3; ++g) {
            const auto [gain, ci] = gain_block(kMain, kGains[g].i, kGains[g].j);
            Json item = Json::object();
            item.set("gain", gain);
            item.set("CI", pair(ci));
            all.set(kGains[g].label, std::move(item));
        }
        t2.set("all_main", std::move(all));
    }
    out.set("T2", std::move(t2));

    {
        std::map<std::string, std::uint64_t> cross;
        for (const ReplicaStats& st : reps) {
            for (const auto& [key, count] : st.cross) {
                cross[key] += count;
            }
        }
        Json c = Json::object();
        for (const auto& [key, count] : cross) {
            c.set(key, count);
        }
        Json t3 = Json::object();
        t3.set("cross_anchor_start_to_pre_event", std::move(c));
        t3.set("stable", t1_block(kStable, 1, stable_eta, stable_y));
        out.set("T3", std::move(t3));
    }

    {
        const std::vector<double>& p = pt[kExtrap];
        Json ex = Json::object();
        ex.set("rows", p[Layout::kN]);
        if (p[Layout::kO] > 0.0) {
            const auto [gain, ci] = gain_block(kExtrap, kJL, kJ0);
            ex.set("events", p[Layout::kO]);
            ex.set("O_over_E", p[Layout::kO] / p[Layout::e(kJL)]);
            ex.set("O_over_E_CI", pair(oe_interval(kExtrap)));
            ex.set("gain_ML_M0", gain);
            ex.set("gain_ML_M0_CI", pair(ci));
        } else {
            ex.set("events", 0);
        }
        out.set("extrap", std::move(ex));
    }

    {
        // Re-fitted slopes on the main rows of each age, for description.
        Json refit = Json::object();
        constexpr std::array<std::size_t, 4> kRefit{kJL, kJR2, kJR, kJLR2};
        for (std::size_t a = 0; a < layout.ages; ++a) {
            std::vector<std::uint8_t> sa;
            std::vector<std::uint8_t> ya;
            std::vector<double> la;
            std::vector<double> r2a;
            std::vector<double> ra;
            for (std::size_t i = 0; i < y.size(); ++i) {
                if (age[i] == a) {
                    sa.push_back(strat[i]);
                    ya.push_back(y[i]);
                    la.push_back(ln_l[i]);
                    r2a.push_back(ln_r2[i]);
                    ra.push_back(ln_r[i]);
                }
            }
            Json by_model = Json::object();
            for (const std::size_t j : kRefit) {
                const LockedModel& locked = fits.cells[w_index][a].models[j];
                stats::StrataRows rows;
                rows.stratum = sa;
                rows.y = ya;
                rows.strata = kStrata;
                for (const Term t : locked.terms) {
                    rows.x.push_back(t == Term::kLnL ? std::span<const double>(la)
                                     : t == Term::kLnR2 ? std::span<const double>(r2a)
                                                        : std::span<const double>(ra));
                }
                by_model.set(std::string(kScoreModels[j]),
                             Json::array_of(stats::fit_poisson_strata(rows, executor).beta));
            }
            by_model.set("locked_ML", Json::array_of(fits.cells[w_index][a].models[kJL].beta));
            refit.set(fits.age_keys[a], std::move(by_model));
        }
        out.set("refit_beta", std::move(refit));
    }

    {
        std::array<Tab3, kStrata> strata{};
        std::array<Tab3, kLrawBins> lbin{};
        std::array<Tab3, kLrawBins> lbin_ext{};
        for (const ReplicaStats& st : reps) {
            for (std::size_t k = 0; k < kStrata; ++k) {
                for (std::size_t c = 0; c < 3; ++c) {
                    strata[k][c] += st.strata[k][c];
                }
            }
            for (std::size_t i = 0; i < kLrawBins; ++i) {
                for (std::size_t c = 0; c < 3; ++c) {
                    lbin[i][c] += st.lbin[i][c];
                    lbin_ext[i][c] += st.lbin_ext[i][c];
                }
            }
        }
        constexpr std::array<const char*, 3> kLabels{"DD", "DO", "OO"};
        Json by_stratum = Json::array();
        for (std::size_t k = 0; k < kStrata; ++k) {
            Json item = Json::object();
            item.set("stratum", static_cast<std::uint64_t>(k));
            item.set("dsum", static_cast<std::uint64_t>(k / 3));
            item.set("lab", kLabels[k % 3]);
            item.set("rows", strata[k][0]);
            item.set("O", strata[k][1]);
            item.set("E", strata[k][2]);
            by_stratum.push(std::move(item));
        }
        out.set("by_stratum", std::move(by_stratum));
        const auto lraw_table = [](const std::array<Tab3, kLrawBins>& tab) {
            Json list = Json::array();
            for (std::size_t i = 0; i < kLrawBins; ++i) {
                if (!(tab[i][0] > 0.0)) {
                    continue;
                }
                Json item = Json::object();
                Json range = Json::array();
                range.push(kLrawEdges[i]);
                range.push(kLrawEdges[i + 1]);
                item.set("Lraw", std::move(range));
                item.set("rows", tab[i][0]);
                item.set("O", tab[i][1]);
                item.set("E", tab[i][2]);
                list.push(std::move(item));
            }
            return list;
        };
        out.set("by_Lraw", lraw_table(lbin));
        out.set("by_Lraw_extrap", lraw_table(lbin_ext));
    }
    return out;
}

}  // namespace mnemo::analysis::risk

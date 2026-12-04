#include "analysis/risk/risk_fit.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <format>
#include <stdexcept>
#include <utility>

#include "io/sha256.hpp"
#include "stats/poisson_strata.hpp"

namespace mnemo::analysis::risk {
namespace {

std::string shortest(double value) {
    char buffer[64];
    const auto [end, error] = std::to_chars(buffer, buffer + sizeof(buffer), value);
    (void)error;
    return std::string(buffer, end);
}

}  // namespace

std::string_view term_name(Term term) noexcept {
    switch (term) {
    case Term::kLnL:
        return "lnL";
    case Term::kLnR2:
        return "lnR2";
    case Term::kLnR:
        return "lnR";
    }
    return "?";
}

std::vector<ModelSpec> parse_models(std::string_view list) {
    std::vector<ModelSpec> models;
    std::size_t start = 0;
    while (start <= list.size()) {
        const std::size_t comma = std::min(list.find(',', start), list.size());
        const std::string_view name = list.substr(start, comma - start);
        start = comma + 1;
        if (name.empty()) {
            throw std::invalid_argument(std::format("models \"{}\": an empty name", list));
        }
        ModelSpec spec{std::string(name), {}};
        if (name != "M0") {
            if (name.front() != 'M' || name.size() < 2) {
                throw std::invalid_argument(std::format("model \"{}\": names are M0 or M followed by L, R2, R joined by +", name));
            }
            std::string_view rest = name.substr(1);
            while (!rest.empty()) {
                const std::size_t plus = std::min(rest.find('+'), rest.size());
                const std::string_view token = rest.substr(0, plus);
                rest = plus < rest.size() ? rest.substr(plus + 1) : std::string_view{};
                Term term{};
                if (token == "L") {
                    term = Term::kLnL;
                } else if (token == "R2") {
                    term = Term::kLnR2;
                } else if (token == "R") {
                    term = Term::kLnR;
                } else {
                    throw std::invalid_argument(std::format("model \"{}\": unknown term \"{}\" (L, R2 or R)", name, token));
                }
                for (const Term t : spec.terms) {
                    if (t == term) {
                        throw std::invalid_argument(std::format("model \"{}\": term {} twice", name, token));
                    }
                }
                spec.terms.push_back(term);
            }
        }
        for (const ModelSpec& m : models) {
            if (m.name == spec.name) {
                throw std::invalid_argument(std::format("model \"{}\" given twice", spec.name));
            }
        }
        models.push_back(std::move(spec));
        if (comma == list.size()) {
            break;
        }
    }
    return models;
}

std::string weight_key(double w) {
    std::string text = shortest(w);
    if (text.find_first_of(".eE") == std::string::npos) {
        text += ".0";
    }
    return text;
}

std::string age_key(double age) {
    if (age == std::trunc(age) && std::abs(age) < 1e15) {
        return std::format("{}", static_cast<std::int64_t>(age));
    }
    return shortest(age);
}

void check_same_windows(const RowsHeader& first, const RowsHeader& other, const std::string& name) {
    if (other.ages != first.ages || other.half != first.half || other.horizon != first.horizon ||
        other.weights != first.weights) {
        throw std::invalid_argument(
            std::format("{}: its windows or w differ from those of the first rows file", name));
    }
}

FitData load_fit_data(std::vector<RowsInput> inputs, double rmin, exec::Executor& executor) {
    if (inputs.empty()) {
        throw std::invalid_argument("risk fit: no rows file");
    }
    struct Loaded {
        RowsHeader header;
        std::vector<std::vector<FitCell>> cells;           // [w][window]
        std::vector<std::vector<std::vector<std::uint32_t>>> lraw;  // [w][window], ln L formed once w is known
        std::string sha256;
        std::size_t rows = 0;
    };
    std::vector<Loaded> loaded(inputs.size());
    executor.for_each_dynamic(inputs.size(), [&](std::size_t f, std::size_t) {
        Loaded& out = loaded[f];
        out.sha256 = io::sha256_file(inputs[f].path);
        out.header = read_rows_file(inputs[f].path, [&](FrameRows&& frame) {
            const std::size_t n = frame.rows.size();
            out.rows += n;
            if (n == 0) {
                return;
            }
            const std::size_t nw = frame.rf.size() / n;
            if (out.cells.empty()) {
                out.cells.resize(nw);
                out.lraw.resize(nw);
            }
            if (out.cells.size() != nw || frame.r2.size() != frame.rf.size()) {
                throw std::invalid_argument(std::format("{}: frames with different numbers of w", inputs[f].name));
            }
            for (std::size_t k = 0; k < nw; ++k) {
                if (out.cells[k].size() <= frame.window) {
                    out.cells[k].resize(static_cast<std::size_t>(frame.window) + 1);
                    out.lraw[k].resize(static_cast<std::size_t>(frame.window) + 1);
                }
                FitCell& cell = out.cells[k][frame.window];
                std::vector<std::uint32_t>& lraw = out.lraw[k][frame.window];
                for (std::size_t i = 0; i < n; ++i) {
                    const double rf = frame.rf[k * n + i];
                    if (!(rf >= rmin)) {
                        continue;
                    }
                    const RiskRow& row = frame.rows[i];
                    cell.stratum.push_back(row.stratum());
                    cell.y.push_back(row.hit);
                    lraw.push_back(row.lraw);
                    cell.ln_r2.push_back(std::log(frame.r2[k * n + i]));
                    cell.ln_r.push_back(std::log(rf));
                    cell.lraw_min = std::min(cell.lraw_min, row.lraw);
                    cell.lraw_max = std::max(cell.lraw_max, row.lraw);
                }
            }
        });
        if (out.cells.size() > out.header.weights.size()) {
            throw std::invalid_argument(std::format("{}: more w in the frames than in the header", inputs[f].name));
        }
        for (std::size_t k = 0; k < out.cells.size(); ++k) {
            const double inverse_w = 1.0 / out.header.weights[k];
            for (std::size_t a = 0; a < out.cells[k].size(); ++a) {
                FitCell& cell = out.cells[k][a];
                cell.ln_l.reserve(out.lraw[k][a].size());
                for (const std::uint32_t lraw : out.lraw[k][a]) {
                    cell.ln_l.push_back(std::log(static_cast<double>(lraw) + inverse_w));
                }
                out.lraw[k][a] = {};
            }
        }
    });
    FitData data;
    data.header = loaded.front().header;
    const std::size_t nw = data.header.weights.size();
    const std::size_t nage = data.header.ages.size();
    data.cells.assign(nw, std::vector<FitCell>(nage));
    for (std::size_t f = 0; f < loaded.size(); ++f) {
        Loaded& part = loaded[f];
        check_same_windows(data.header, part.header, inputs[f].name);
        inputs[f].sha256 = part.sha256;
        inputs[f].rows = part.rows;
        data.rows_total += part.rows;
        data.mismatched_frames += part.header.checks.mismatched_frames;
        data.tree_rows += part.header.checks.tree_rows;
        data.tree_worst = std::max(data.tree_worst, part.header.checks.tree_worst);
        for (std::size_t k = 0; k < part.cells.size() && k < nw; ++k) {
            for (std::size_t a = 0; a < part.cells[k].size() && a < nage; ++a) {
                FitCell& into = data.cells[k][a];
                FitCell& from = part.cells[k][a];
                into.stratum.insert(into.stratum.end(), from.stratum.begin(), from.stratum.end());
                into.y.insert(into.y.end(), from.y.begin(), from.y.end());
                into.ln_l.insert(into.ln_l.end(), from.ln_l.begin(), from.ln_l.end());
                into.ln_r2.insert(into.ln_r2.end(), from.ln_r2.begin(), from.ln_r2.end());
                into.ln_r.insert(into.ln_r.end(), from.ln_r.begin(), from.ln_r.end());
                into.lraw_min = std::min(into.lraw_min, from.lraw_min);
                into.lraw_max = std::max(into.lraw_max, from.lraw_max);
                from = FitCell{};
            }
        }
    }
    data.inputs = std::move(inputs);
    return data;
}

io::Json fit_risk_models(const FitData& data, const std::vector<ModelSpec>& models, double rmin,
                         exec::Executor& executor, std::vector<std::string>* log) {
    using io::Json;
    Json doc = Json::object();
    doc.set("format", "mnemo risk coefficients");
    doc.set("version", 1);
    doc.set("created_by", "mnemo -risk-fit");
    Json inputs = Json::array();
    for (const RowsInput& input : data.inputs) {
        Json item = Json::object();
        item.set("file", input.name);
        item.set("sha256", input.sha256);
        item.set("rows", static_cast<std::uint64_t>(input.rows));
        inputs.push(std::move(item));
    }
    doc.set("rows_files", std::move(inputs));
    doc.set("files", static_cast<std::uint64_t>(data.inputs.size()));
    doc.set("rows_total", static_cast<std::uint64_t>(data.rows_total));
    doc.set("mismatched_frames", static_cast<std::uint64_t>(data.mismatched_frames));
    doc.set("tree_identity_worst", data.tree_worst);
    doc.set("tree_identity_checks", static_cast<std::uint64_t>(data.tree_rows));
    doc.set("stratum_index", "3*dsum + lab (lab = number of O labels: 0 DD, 1 DO, 2 OO)");
    doc.set("r_min", rmin);
    doc.set("ages", Json::array_of(data.header.ages));
    doc.set("half", data.header.half);
    doc.set("horizon", data.header.horizon);
    doc.set("weights", Json::array_of(data.header.weights));
    doc.set("newton", "intercepts profiled per stratum; Newton on beta from 0, stop after the first step with max |step| < 1e-9");
    Json fits = Json::object();
    const auto has_m0 = [&] {
        for (const ModelSpec& m : models) {
            if (m.name == "M0") {
                return true;
            }
        }
        return false;
    }();
    for (std::size_t k = 0; k < data.header.weights.size(); ++k) {
        const double w = data.header.weights[k];
        Json by_age = Json::object();
        for (std::size_t a = 0; a < data.header.ages.size(); ++a) {
            const FitCell& cell = data.cells[k][a];
            Json entry = Json::object();
            std::uint64_t events = 0;
            for (const std::uint8_t y : cell.y) {
                events += y;
            }
            entry.set("rows", static_cast<std::uint64_t>(cell.y.size()));
            entry.set("events", events);
            std::vector<std::uint64_t> strata_rows;
            std::vector<std::uint64_t> strata_events;
            double loglik_m0 = 0.0;
            std::vector<std::pair<std::string, Json>> fitted;
            std::vector<double> logliks;
            for (const ModelSpec& model : models) {
                stats::StrataRows rows;
                rows.stratum = cell.stratum;
                rows.y = cell.y;
                rows.strata = kStrata;
                for (const Term term : model.terms) {
                    rows.x.push_back(term == Term::kLnL ? std::span<const double>(cell.ln_l)
                                     : term == Term::kLnR2 ? std::span<const double>(cell.ln_r2)
                                                           : std::span<const double>(cell.ln_r));
                }
                const stats::PoissonFit fit = stats::fit_poisson_strata(rows, executor);
                strata_rows = fit.strata_rows;
                strata_events = fit.strata_events;
                Json m = Json::object();
                Json terms = Json::array();
                for (const Term term : model.terms) {
                    terms.push(std::string(term_name(term)));
                }
                m.set("terms", std::move(terms));
                m.set("alpha", Json::array_of(fit.alpha));
                m.set("beta", Json::array_of(fit.beta));
                m.set("loglik", fit.loglik);
                m.set("iterations", static_cast<std::uint64_t>(fit.iterations));
                if (model.name == "M0") {
                    loglik_m0 = fit.loglik;
                }
                logliks.push_back(fit.loglik);
                fitted.emplace_back(model.name, std::move(m));
                if (log != nullptr) {
                    std::string beta;
                    for (const double b : fit.beta) {
                        beta += std::format(" {:.6f}", b);
                    }
                    log->push_back(std::format("w {} age {}: {} rows {} events {}: beta{} loglik {:.6f} ({} steps)",
                                               weight_key(w), age_key(data.header.ages[a]), model.name, cell.y.size(),
                                               events, beta.empty() ? " -" : beta, fit.loglik, fit.iterations));
                }
            }
            Json model_docs = Json::object();
            for (std::size_t j = 0; j < fitted.size(); ++j) {
                if (has_m0 && events > 0) {
                    fitted[j].second.set("gain_vs_M0_in_sample", (logliks[j] - loglik_m0) / static_cast<double>(events));
                }
                model_docs.set(fitted[j].first, std::move(fitted[j].second));
            }
            entry.set("strata_rows", Json::array_of(strata_rows));
            entry.set("strata_events", Json::array_of(strata_events));
            entry.set("Lraw_max", static_cast<std::uint32_t>(cell.y.empty() ? 0 : cell.lraw_max));
            entry.set("Lraw_min", static_cast<std::uint32_t>(cell.y.empty() ? 0 : cell.lraw_min));
            entry.set("models", std::move(model_docs));
            by_age.set(age_key(data.header.ages[a]), std::move(entry));
        }
        fits.set(weight_key(w), std::move(by_age));
    }
    doc.set("fits", std::move(fits));
    return doc;
}

}  // namespace mnemo::analysis::risk

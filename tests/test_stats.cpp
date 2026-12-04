// Tests of the pieces under -risk-fit and -risk-score: SHA-256, JSON, .npy integers, bootstrap indices,
// block_reduce, the stratified Poisson fit, the calibration slopes and the type-7 quantile, and the verdicts of
// -risk-score.
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "analysis/risk/risk_score.hpp"
#include "exec/executor.hpp"
#include "io/json.hpp"
#include "io/npy.hpp"
#include "io/sha256.hpp"
#include "stats/block_reduce.hpp"
#include "stats/calibration.hpp"
#include "stats/bootstrap.hpp"
#include "stats/poisson_strata.hpp"
#include "test_framework.hpp"
#include "test_support.hpp"

namespace mnemo {
namespace {

MNEMO_TEST(sha256_known_vectors) {
    // FIPS 180-4 examples, and a message across several blocks fed in uneven pieces.
    CHECK(io::sha256_hex("") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
    CHECK(io::sha256_hex("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    CHECK(io::sha256_hex("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq") ==
          "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1");
    const std::string million(1000000, 'a');
    CHECK(io::sha256_hex(million) == "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0");
    io::Sha256 pieces;
    for (std::size_t at = 0, step = 1; at < million.size(); at += step, step = step % 131 + 7) {
        pieces.update(std::string_view(million).substr(at, step));
    }
    const auto digest = pieces.digest();
    CHECK(io::to_hex(digest) == "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0");

    const test::TempDir dir("sha256_file");
    const std::filesystem::path file = dir.path() / "coef.json";
    std::ofstream(file, std::ios::binary) << "abc";
    io::write_sha256_file(file);
    CHECK(io::check_sha256_file(file) == dir.path() / "coef.json.sha256");
    // A lock's own hash file: the extension replaced, "<hex> *name".
    std::filesystem::remove(dir.path() / "coef.json.sha256");
    std::ofstream(dir.path() / "coef.sha256") << "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad *coef.json\n";
    CHECK(io::check_sha256_file(file) == dir.path() / "coef.sha256");
    std::ofstream(file, std::ios::binary) << "abd";
    bool refused = false;
    try {
        (void)io::check_sha256_file(file);
    } catch (const std::exception&) {
        refused = true;
    }
    CHECK(refused);
}

MNEMO_TEST(json_round_trip_and_python_numbers) {
    io::Json doc = io::Json::object();
    doc.set("name", "ĐẠT \"quoted\"\n");
    doc.set("count", 2000);
    doc.set("tenth", 0.1);
    doc.set("big", 1e300);
    doc.set("negative_zero", -0.0);
    doc.set("missing", std::numeric_limits<double>::quiet_NaN());
    doc.set("flags", io::Json::array_of(std::vector<bool>{true, false}));
    doc.set("values", io::Json::array_of(std::vector<double>{1.0, -2.5, 1.0 / 3.0}));
    doc.set("count", 2001);  // replaced in place
    const std::string text = doc.dump();
    const io::Json back = io::parse_json(text);
    CHECK(back.members().size() == 8 && back.members()[1].first == "count");
    CHECK(back.at("name").string() == "ĐẠT \"quoted\"\n");
    CHECK(back.at("count").number() == 2001.0);
    CHECK(back.at("tenth").number() == 0.1 && back.at("big").number() == 1e300);
    CHECK(std::signbit(back.at("negative_zero").number()));
    CHECK(back.at("missing").is_null() && std::isnan(back.at("missing").number_or_nan()));
    CHECK(back.at("flags").items()[0].boolean() && !back.at("flags").items()[1].boolean());
    CHECK(back.at("values").numbers() == (std::vector<double>{1.0, -2.5, 1.0 / 3.0}));
    CHECK(back.dump() == text);
    CHECK(io::json_number(2000.0) == "2000" && io::json_number(0.1) == "0.1" && io::json_number(-0.0) == "-0.0");
    // Python's json writes NaN and the infinities as bare words.
    const io::Json py = io::parse_json(R"({"a": NaN, "b": -Infinity, "c": [1e-5, null], "d": "Đ"})");
    CHECK(std::isnan(py.at("a").number()) && py.at("b").number() == -std::numeric_limits<double>::infinity());
    CHECK(py.at("c").numbers()[0] == 1e-5 && std::isnan(py.at("c").numbers()[1]));
    CHECK(py.at("d").string() == "Đ");
    bool refused = false;
    try {
        (void)io::parse_json(R"({"a": 1,})");
    } catch (const std::invalid_argument&) {
        refused = true;
    }
    CHECK(refused);
}

MNEMO_TEST(npy_integers_read_back) {
    const test::TempDir dir("npy_integers");
    const std::vector<std::int64_t> values{38, 33, -1, 0, 7, 39};
    const std::array<std::size_t, 2> shape{2, 3};
    {
        std::ofstream out(dir.path() / "m.npy", std::ios::binary);
        const std::string header = io::npy_header(shape, "<i8");
        out.write(header.data(), static_cast<std::streamsize>(header.size()));
        out.write(reinterpret_cast<const char*>(values.data()), static_cast<std::streamsize>(values.size() * 8));
    }
    const io::NpyIntegers m = io::read_npy_integers(dir.path() / "m.npy");
    CHECK(m.shape == (std::vector<std::size_t>{2, 3}) && m.values == values);
    const std::vector<std::int32_t> small{5, -6, 7};
    io::write_npy(dir.path() / "v.npy", "<i4", small.size(), small.data(), small.size() * 4);
    const io::NpyIntegers v = io::read_npy_integers(dir.path() / "v.npy");
    CHECK(v.shape == (std::vector<std::size_t>{3}) && v.values == (std::vector<std::int64_t>{5, -6, 7}));
    const std::vector<double> reals{1.0};
    io::write_npy(dir.path() / "f.npy", "<f8", 1, reals.data(), 8);
    bool refused = false;
    try {
        (void)io::read_npy_integers(dir.path() / "f.npy");
    } catch (const std::exception&) {
        refused = true;
    }
    CHECK(refused);
}

MNEMO_TEST(bootstrap_indices_from_philox) {
    // The generator itself is checked against Random123 in test_md.cpp (philox_matches_known_answers).
    // Indices in range, a pure function of the seed, and close to uniform: chi-square over 40 cells with 39
    // degrees of freedom stays far below its 1e-6 tail (about 95).
    const std::vector<std::uint32_t> a = stats::philox_bootstrap_indices(20261203, 2000, 40);
    CHECK(a == stats::philox_bootstrap_indices(20261203, 2000, 40));
    CHECK(a != stats::philox_bootstrap_indices(20261204, 2000, 40));
    std::array<double, 40> counts{};
    for (const std::uint32_t v : a) {
        CHECK(v < 40);
        counts[v] += 1.0;
    }
    double chi2 = 0.0;
    for (const double c : counts) {
        chi2 += (c - 2000.0) * (c - 2000.0) / 2000.0;
    }
    test::note(std::format("2000 x 40 indices: chi-square {:.1f} on 39 degrees of freedom", chi2));
    CHECK(chi2 < 95.0);
}

MNEMO_TEST(block_reduce_is_the_same_at_any_thread_count) {
    const std::size_t rows = 3 * stats::kReduceBlock + 17;
    std::vector<double> x(rows);
    for (std::size_t i = 0; i < rows; ++i) {
        x[i] = std::sin(0.37 * static_cast<double>(i)) * 1e3 + 1e-3 * static_cast<double>(i % 7);
    }
    const auto sums = [&](std::size_t threads) {
        exec::Executor executor(threads);
        return stats::block_reduce(rows, 2, executor, [&](std::size_t begin, std::size_t end, double* acc) {
            for (std::size_t i = begin; i < end; ++i) {
                acc[0] += x[i];
                acc[1] += 1.0;
            }
        });
    };
    const std::vector<double> one = sums(1);
    CHECK(one == sums(3) && one == sums(8));
    CHECK(one[1] == static_cast<double>(rows));
    long double exact = 0.0L;
    for (const double v : x) {
        exact += v;
    }
    CHECK_NEAR(one[0], static_cast<double>(exact), 1e-9);
}

// Rows of a stratified Poisson model whose maximum is known: in every stratum the rates of the cells are exactly
// multiplicative, so beta are the log rate ratios, alpha the log base rates and l = sum Y ln rate - sum Y.
struct Synthetic {
    std::vector<std::uint8_t> stratum;
    std::vector<std::uint8_t> y;
    std::vector<double> x1;
    std::vector<double> x2;
    void cell(std::uint8_t k, double v1, double v2, std::size_t rows, std::size_t events, std::size_t copies) {
        for (std::size_t c = 0; c < copies; ++c) {
            for (std::size_t i = 0; i < rows; ++i) {
                stratum.push_back(k);
                y.push_back(i < events ? 1 : 0);
                x1.push_back(v1);
                x2.push_back(v2);
            }
        }
    }
};

MNEMO_TEST(poisson_strata_finds_the_known_maximum) {
    Synthetic s;
    const std::size_t copies = 30;  // past several reduce blocks
    // Stratum 0: base rate 0.1; stratum 4: base rate 0.05; x1 doubles the rate, x2 triples it.
    for (const auto& [k, base, n] : {std::tuple<std::uint8_t, double, std::size_t>{0, 0.1, 100}, {4, 0.05, 200}}) {
        const double rows = static_cast<double>(n);
        s.cell(k, 0.0, 0.0, n, static_cast<std::size_t>(std::lround(rows * base)), copies);
        s.cell(k, 1.0, 0.0, n, static_cast<std::size_t>(std::lround(rows * base * 2.0)), copies);
        s.cell(k, 0.0, 1.0, n, static_cast<std::size_t>(std::lround(rows * base * 3.0)), copies);
        s.cell(k, 1.0, 1.0, n, static_cast<std::size_t>(std::lround(rows * base * 6.0)), copies);
    }
    s.cell(7, 0.5, 0.5, 50, 0, copies);  // a stratum without events
    const auto fit = [&](std::size_t terms, std::size_t threads) {
        stats::StrataRows rows;
        rows.stratum = s.stratum;
        rows.y = s.y;
        rows.strata = 9;
        if (terms >= 1) {
            rows.x.push_back(s.x1);
        }
        if (terms >= 2) {
            rows.x.push_back(s.x2);
        }
        exec::Executor executor(threads);
        return stats::fit_poisson_strata(rows, executor);
    };
    const stats::PoissonFit two = fit(2, 1);
    CHECK(two.beta.size() == 2);
    CHECK_NEAR(two.beta[0], std::log(2.0), 1e-12);
    CHECK_NEAR(two.beta[1], std::log(3.0), 1e-12);
    CHECK_NEAR(two.alpha[0], std::log(0.1), 1e-12);
    CHECK_NEAR(two.alpha[4], std::log(0.05), 1e-12);
    CHECK(std::isinf(two.alpha[1]) && two.alpha[1] < 0.0 && std::isinf(two.alpha[7]));
    double expected = 0.0;
    double events = 0.0;
    for (const auto& [base, n] : {std::pair<double, double>{0.1, 100.0}, {0.05, 200.0}}) {
        for (const double factor : {1.0, 2.0, 3.0, 6.0}) {
            const double y = std::round(n * base * factor) * copies;
            expected += y * std::log(base * factor);
            events += y;
        }
    }
    CHECK_NEAR(two.loglik, expected - events, 1e-9 * std::abs(expected));
    CHECK(two.strata_rows[0] == 400 * copies && two.strata_events[4] == 120 * copies && two.strata_rows[7] == 50 * copies);
    test::note(std::format("two terms: {} Newton steps", two.iterations));
    // The same bits at any thread count.
    const stats::PoissonFit two8 = fit(2, 8);
    CHECK(two8.beta == two.beta && two8.alpha == two.alpha && two8.loglik == two.loglik);
    // Strata alone: alpha = ln(Y / N).
    const stats::PoissonFit none = fit(0, 3);
    CHECK_NEAR(none.alpha[0], std::log((10.0 + 20 + 30 + 60) / 400.0), 1e-14);
    CHECK(none.beta.empty() && none.iterations == 0);
    // No event at all: beta NaN, l = 0.
    std::vector<std::uint8_t> zero(s.y.size(), 0);
    stats::StrataRows empty;
    empty.stratum = s.stratum;
    empty.y = zero;
    empty.x.push_back(s.x1);
    exec::Executor executor(2);
    const stats::PoissonFit nothing = stats::fit_poisson_strata(empty, executor);
    CHECK(std::isnan(nothing.beta[0]) && nothing.loglik == 0.0);
}

MNEMO_TEST(calibration_slopes_and_quantile7) {
    // Two values of eta: the slope is the log ratio of their rates, on rows and on bins alike.
    std::vector<double> eta;
    std::vector<std::uint8_t> y;
    for (std::size_t i = 0; i < 6000; ++i) {
        eta.push_back(-3.0);
        y.push_back(i < 600 ? 1 : 0);
    }
    for (std::size_t i = 0; i < 4000; ++i) {
        eta.push_back(-2.5);
        y.push_back(i < 600 ? 1 : 0);
    }
    const double expected = std::log((600.0 / 4000.0) / (600.0 / 6000.0)) / 0.5;
    exec::Executor one(1);
    exec::Executor three(3);
    const double b = stats::slope_exact(eta, y, one);
    CHECK_NEAR(b, expected, 1e-12);
    CHECK(b == stats::slope_exact(eta, y, three));
    const std::vector<double> n{6000.0, 0.0, 4000.0};
    const std::vector<double> es{-18000.0, 0.0, -10000.0};
    const std::vector<double> yb{600.0, 0.0, 600.0};
    CHECK_NEAR(stats::slope_binned(n, es, yb, 600.0 * -3.0 + 600.0 * -2.5), expected, 1e-12);

    // numpy.quantile(v, q) of the default method: (N - 1) q, interpolated.
    std::vector<double> v{4.0, 1.0, 3.0, 2.0};
    CHECK(stats::quantile7(v, 0.25) == 1.75);
    CHECK(stats::quantile7(v, 0.5) == 2.5);
    CHECK(stats::quantile7(v, 1.0) == 4.0 && stats::quantile7(v, 0.0) == 1.0);
    std::vector<double> w(2000);
    for (std::size_t i = 0; i < w.size(); ++i) {
        w[i] = static_cast<double>((i * 7919) % 2000) * 0.5;
    }
    CHECK_NEAR(stats::quantile7(w, 0.025), 0.5 * 49.975, 1e-12);
    CHECK_NEAR(stats::quantile7(w, 0.975), 0.5 * 1949.025, 1e-12);
}

MNEMO_TEST(risk_score_verdicts) {
    // T1 with the default bands, O/E [0.8, 1.25] and b [0.8, 1.2]: inside both with a positive gain passes, an interval
    // wholly outside a band fails, anything else is inconclusive.
    const analysis::risk::ScoreParams params;
    using Ci = std::array<double, 2>;
    CHECK(analysis::risk::t1_decision(Ci{0.9, 1.1}, Ci{0.9, 1.1}, Ci{0.01, 0.05}, params) == "PASS");
    CHECK(analysis::risk::t1_decision(Ci{0.8, 1.25}, Ci{0.8, 1.2}, Ci{1e-9, 0.05}, params) == "PASS");
    CHECK(analysis::risk::t1_decision(Ci{1.3, 1.4}, Ci{0.9, 1.1}, Ci{0.01, 0.05}, params) == "FAIL");
    CHECK(analysis::risk::t1_decision(Ci{0.9, 1.1}, Ci{0.5, 0.7}, Ci{0.01, 0.05}, params) == "FAIL");
    CHECK(analysis::risk::t1_decision(Ci{0.9, 1.3}, Ci{0.9, 1.1}, Ci{0.01, 0.05}, params) == "INCONCLUSIVE");
    CHECK(analysis::risk::t1_decision(Ci{0.9, 1.1}, Ci{0.9, 1.1}, Ci{-0.01, 0.05}, params) == "INCONCLUSIVE");

    // T2: undecided below min_events, otherwise the sign of the gain interval.
    CHECK(analysis::risk::t2_verdict(299.0, Ci{0.01, 0.05}, params) == "INCONCLUSIVE (fewer than 300 events)");
    CHECK(analysis::risk::t2_verdict(300.0, Ci{0.01, 0.05}, params) == "positive");
    CHECK(analysis::risk::t2_verdict(300.0, Ci{-0.05, -0.01}, params) == "negative");
    CHECK(analysis::risk::t2_verdict(300.0, Ci{-0.01, 0.05}, params) == "not separated from 0");
}

}  // namespace
}  // namespace mnemo

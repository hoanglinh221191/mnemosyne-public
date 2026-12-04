"""Pre-registered criteria of the step-strain measurement (proposal of 12 Nov 2026, sections 5 and 7), computed from the
tables of `mnemo -strain-response` (docs/analysis.md, "Step strain").

    py -3.14 -I tools/strain_criteria.py validate RESPONSE_DIR REFERENCES [--group G]
    py -3.14 -I tools/strain_criteria.py aging RESPONSE_DIR --size L

validate: the step strain against Green-Kubo in equilibrium (section 7). REFERENCES lists `label path` lines, # comments,
    paths relative to it: the stress_acf.csv of `mnemo -analyze` on each replica's stationary stretch, labels as in the
    pairs file. G_ref of a bin is g_no_dpd at a single row's lag, or its time average over the bin.
    A  a_short = sum G_step G_ref / sum G_ref^2 over the single rows (lags 0-0.45 tau0) at E = 0.025: PASS when its
       95 % interval lies within [0.98, 1.02].
    B  a_mid, the same weighted by 1 / var(G_step), over the bins 0.5-16 tau0 at E = 0.05: PASS when the interval
       holds 1 and its half-width is at most 0.15, UNDERPOWERED when it holds 1 and is wider, FAIL when it misses 1.
    C  the simultaneous 95 % band of G_step - G_ref (the bootstrap quantile of max_k |D*_k - D_k| / se_k) over every
       row and bin up to 50 tau0, each amplitude: PASS when it holds 0 everywhere.
    Reported: a_short at E = 0.05, c = G(0.025) / G(0.05) over 0.5-16 tau0, and the largest heat of the first 5 tau0.
aging: per group, section 5.1, the mean over pairs of s and of the largest O-O component of each branch minus the run
    without strain (margins 0.005 and 0.1 L, L the locked endpoint's size), and 5.2, b = G_even / G at E = 0.05 and
    c = G(0.025) / G(0.05) on the pairs that have both, fitted over 0.5-16 tau0 (margin 0.15).
Verdicts as in docs/validation.md: PASS when the interval lies within the margin, FAIL when it lies wholly outside it,
UNDERPOWERED when its half-width exceeds the margin's, INCONCLUSIVE otherwise. Intervals: the 2.5 and 97.5 % quantiles
of 2000 bootstrap resamples of the replica labels, with a fixed seed. A group a/b counts in a as well, as in
-strain-response.
"""
import argparse
import csv
import math
import os
import sys

import numpy as np

RESAMPLES = 2000
SEED = 20261112
MID = (0.5, 16.0)  # tau0: the bins of a_mid, b and c
BAND_END = 50.0    # tau0: the rows and bins of the band


def groups_of(group):
    parts = group.split("/")
    return ["/".join(parts[:k]) for k in range(1, len(parts) + 1)]


def read_pairs(response_dir):
    """Pairs (status ok) of strain_pairs.csv: line -> dict with label, group, hencky, start_step, axis, bins."""
    pairs = {}
    with open(os.path.join(response_dir, "strain_pairs.csv"), encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["status"] != "ok":
                continue
            pair = pairs.setdefault(row["line"], {"label": row["label"], "group": row["group"],
                                                  "hencky": float(row["hencky"]), "start_step": row["start_step"],
                                                  "axis": row["axis"], "bins": {}})
            pair["bins"][int(row["bin"])] = {"single": row["single_row"] == "1", "lo": float(row["lag_lo"]),
                                             "hi": float(row["lag_hi"]), "lag": float(row["lag"]),
                                             "g": float(row["g"]), "g_even": float(row["g_even"])}
    return pairs


def read_checks(response_dir):
    with open(os.path.join(response_dir, "strain_checks.csv"), encoding="utf-8") as f:
        return list(csv.DictReader(f))


def quantiles(draws):
    draws = np.asarray(draws, float)
    draws = draws[np.isfinite(draws)]
    if draws.size < 2:
        return math.nan, math.nan
    return float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))


def verdict(low, high, lo_margin, hi_margin):
    if not (math.isfinite(low) and math.isfinite(high)):
        return "NO DATA"
    if low >= lo_margin and high <= hi_margin:
        return "PASS"
    if high < lo_margin or low > hi_margin:
        return "FAIL"
    if (high - low) / 2 > (hi_margin - lo_margin) / 2:
        return "UNDERPOWERED"
    return "INCONCLUSIVE"


class Resampler:
    """Draws of replica labels: draw r is a list of label indices with replacement."""

    def __init__(self, labels):
        self.labels = sorted(set(labels))
        self.index = {label: k for k, label in enumerate(self.labels)}
        rng = np.random.default_rng(SEED)
        self.draws = rng.integers(0, len(self.labels), size=(RESAMPLES, len(self.labels)))

    def weights(self):
        """(RESAMPLES, labels): how many times each label is drawn."""
        counts = np.zeros((RESAMPLES, len(self.labels)))
        for r in range(RESAMPLES):
            np.add.at(counts[r], self.draws[r], 1.0)
        return counts


def pair_matrix(pairs, bins, key="g"):
    """(pairs, bins) of one value, NaN where missing."""
    return np.array([[p["bins"][b][key] if b in p["bins"] else math.nan for b in bins] for p in pairs])


def label_means(matrix, pair_labels, labels):
    """Per label and bin: sum and count of the finite values of its pairs."""
    sums = np.zeros((len(labels), matrix.shape[1]))
    counts = np.zeros_like(sums)
    index = {label: k for k, label in enumerate(labels)}
    for row, label in zip(matrix, pair_labels):
        finite = np.isfinite(row)
        sums[index[label]] += np.where(finite, row, 0.0)
        counts[index[label]] += finite
    return sums, counts


def bootstrap_means(matrix, pair_labels, resampler):
    """The mean over pairs per bin, and its resampled values (RESAMPLES, bins)."""
    sums, counts = label_means(matrix, pair_labels, resampler.labels)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = sums.sum(axis=0) / counts.sum(axis=0)
        w = resampler.weights()
        draws = (w @ sums) / (w @ counts)
    return mean, draws


def reference_curve(path, bins_info):
    """G_ref per bin from a stress_acf.csv: g_no_dpd at a single row's lag, or its time average over [lo, hi)."""
    lags, values = [], []
    with open(path, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            lags.append(float(row["lag_time"]))
            values.append(float(row["g_no_dpd"]))
    lags, values = np.array(lags), np.array(values)
    out = []
    for info in bins_info:
        if info["single"]:
            k = np.argmin(np.abs(lags - info["lo"]))
            out.append(values[k] if abs(lags[k] - info["lo"]) < 1e-9 + 1e-9 * info["lo"] else math.nan)
            continue
        if lags[-1] < info["lo"]:
            out.append(math.nan)
            continue
        hi = min(info["hi"], lags[-1])
        grid = np.linspace(info["lo"], hi, 401)
        out.append(float(np.mean(np.interp(grid, lags, values))))
    return np.array(out)


def fitted_ratio(numerator, denominator, weights):
    """sum w x y / sum w y^2 over the bins where all are finite."""
    ok = np.isfinite(numerator) & np.isfinite(denominator) & np.isfinite(weights)
    if not ok.any():
        return math.nan
    return float(np.sum(weights[ok] * numerator[ok] * denominator[ok]) / np.sum(weights[ok] * denominator[ok] ** 2))


def read_references(path):
    refs = {}
    base = os.path.dirname(os.path.abspath(path))
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.split("#", 1)[0].strip()
            if line:
                label, file = line.split(None, 1)
                refs[label] = file if os.path.isabs(file) else os.path.join(base, file)
    return refs


def curve_bins(pairs):
    """The bins of the pairs, ascending, with their lags."""
    info = {}
    for p in pairs:
        for b, v in p["bins"].items():
            info.setdefault(b, v)
    order = sorted(info)
    return order, [info[b] for b in order]


def validate(args):
    pairs = [p for p in read_pairs(args.response_dir).values() if args.group is None or args.group in groups_of(p["group"])]
    refs = read_references(args.references)
    report = []
    for hencky in sorted({p["hencky"] for p in pairs}):
        chosen = [p for p in pairs if p["hencky"] == hencky]
        bins, info = curve_bins(chosen)
        labels = [p["label"] for p in chosen]
        missing = sorted(set(labels) - set(refs))
        if missing:
            sys.exit(f"no stress_acf.csv for the labels {', '.join(missing)}")
        resampler = Resampler(labels)
        step, step_draws = bootstrap_means(pair_matrix(chosen, bins), labels, resampler)
        ref_rows = np.array([reference_curve(refs[label], info) for label in resampler.labels])
        w = resampler.weights()
        ref = ref_rows.mean(axis=0)
        ref_draws = (w @ np.nan_to_num(ref_rows)) / w.sum(axis=1, keepdims=True)
        single = np.array([i["single"] for i in info])
        mid = np.array([(not i["single"]) and i["lo"] >= MID[0] - 1e-9 and i["hi"] <= MID[1] + 1e-9 for i in info])
        band = np.array([i["lo"] < BAND_END for i in info]) & np.isfinite(ref)
        # A
        a_short = fitted_ratio(step[single], ref[single], np.ones(single.sum()))
        a_short_draws = [fitted_ratio(step_draws[r][single], ref_draws[r][single], np.ones(single.sum()))
                         for r in range(RESAMPLES)]
        lo, hi = quantiles(a_short_draws)
        report.append(("A", hencky, "a_short", a_short, lo, hi,
                       verdict(lo, hi, 0.98, 1.02) if hencky == min(p["hencky"] for p in pairs) else "reported"))
        # B
        var = np.nanvar(step_draws, axis=0, ddof=1)
        weights = np.where(var > 0, 1.0 / var, math.nan)
        a_mid = fitted_ratio(step[mid], ref[mid], weights[mid])
        a_mid_draws = [fitted_ratio(step_draws[r][mid], ref_draws[r][mid], weights[mid]) for r in range(RESAMPLES)]
        lo, hi = quantiles(a_mid_draws)
        if not (math.isfinite(lo) and math.isfinite(hi)):
            b_verdict = "NO DATA"
        elif lo > 1.0 or hi < 1.0:
            b_verdict = "FAIL"
        else:
            b_verdict = "PASS" if (hi - lo) / 2 <= 0.15 else "UNDERPOWERED"
        report.append(("B", hencky, "a_mid", a_mid, lo, hi,
                       b_verdict if hencky == max(p["hencky"] for p in pairs) else "reported"))
        # C
        diff = step - ref
        diff_draws = step_draws - ref_draws
        se = np.nanstd(diff_draws, axis=0, ddof=1)
        use = band & np.isfinite(diff) & (se > 0)
        t = np.nanmax(np.abs(diff_draws[:, use] - diff[use]) / se[use], axis=1)
        c95 = float(np.quantile(t, 0.95))
        outside = int(np.sum(np.abs(diff[use]) > c95 * se[use]))
        report.append(("C", hencky, f"bins outside the band (c95 {c95:.3g}, {int(use.sum())} bins)", outside,
                       math.nan, math.nan, "PASS" if outside == 0 else "FAIL"))
        for k in np.nonzero(use)[0][:12]:
            print(f"  E {hencky}: bin {bins[k]} lag {info[k]['lo']:.4g}-{info[k]['hi']:.4g}: G_step {step[k]:.5g} "
                  f"G_ref {ref[k]:.5g} band +-{c95 * se[k]:.3g}")
    # c and heat
    by_key = {}
    for p in pairs:
        by_key.setdefault((p["label"], p["group"], p["start_step"], p["axis"]), {})[p["hencky"]] = p
    both = [v for v in by_key.values() if len(v) == 2]
    if both:
        small, large = sorted(both[0])
        report.append(c_ratio([v[small] for v in both], [v[large] for v in both], "validation"))
    for line in report:
        print_report_line(line)
    write_report(os.path.join(args.response_dir, "criteria_validate.csv"), report)
    heat_summary(args.response_dir)


def c_ratio(small_pairs, large_pairs, group):
    bins, info = curve_bins(large_pairs)
    labels = [p["label"] for p in large_pairs]
    resampler = Resampler(labels)
    g_small, small_draws = bootstrap_means(pair_matrix(small_pairs, bins), labels, resampler)
    g_large, large_draws = bootstrap_means(pair_matrix(large_pairs, bins), labels, resampler)
    mid = np.array([(not i["single"]) and i["lo"] >= MID[0] - 1e-9 and i["hi"] <= MID[1] + 1e-9 for i in info])
    var = np.nanvar(large_draws, axis=0, ddof=1)
    weights = np.where(var > 0, 1.0 / var, math.nan)
    c = fitted_ratio(g_small[mid], g_large[mid], weights[mid])
    draws = [fitted_ratio(small_draws[r][mid], large_draws[r][mid], weights[mid]) for r in range(RESAMPLES)]
    lo, hi = quantiles(draws)
    return ("5.2 c", small_pairs[0]["hencky"], f"c = G({small_pairs[0]['hencky']}) / G({large_pairs[0]['hencky']}), "
            f"{group}, {len(large_pairs)} pairs", c, lo, hi, verdict(lo, hi, 0.85, 1.15))


def heat_summary(response_dir):
    path = os.path.join(response_dir, "strain_heat.csv")
    peaks = {}
    with open(path, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            zero = float(row["t_zero"])
            for side in ("t_plus", "t_minus"):
                value = float(row[side])
                if math.isfinite(value) and math.isfinite(zero):
                    key = (row["hencky"], float(row["lag"]))
                    peaks.setdefault(key, []).append(value / zero - 1.0)
    for hencky in sorted({k[0] for k in peaks}, key=float):
        series = sorted((lag, np.mean(v)) for (h, lag), v in peaks.items() if h == hencky)
        top = max(series, key=lambda x: x[1])
        print(f"heat, E {hencky}: mean (T - T0) / T0 peaks at {top[1]:+.4f} at lag {top[0]:.3g} tau0; "
              + ", ".join(f"{lag:g}: {value:+.4f}" for lag, value in series if lag in (0.05, 0.1, 0.25, 0.5, 1, 2, 5)))


def aging(args):
    pairs = read_pairs(args.response_dir)
    checks = read_checks(args.response_dir)
    report = []
    groups = sorted({g for row in checks for g in groups_of(row["group"])})
    for group in groups:
        rows = [row for row in checks if group in groups_of(row["group"]) and float(row["hencky"]) == args.main]
        if not rows:
            continue
        labels = [row["label"] for row in rows]
        resampler = Resampler(labels)
        for name, margin in (("s", 0.005), ("largest", 0.1 * args.size)):
            for side in ("plus", "minus"):
                diff = np.array([[float(row[f"{name}_{side}"]) - float(row[f"{name}_zero"])] for row in rows])
                mean, draws = bootstrap_means(diff, labels, resampler)
                lo, hi = quantiles(draws[:, 0])
                report.append(("5.1", args.main, f"{group}: {name}_{side} - {name}_zero", float(mean[0]), lo, hi,
                               verdict(lo, hi, -margin, margin)))
        chosen = [p for p in pairs.values() if group in groups_of(p["group"]) and p["hencky"] == args.main]
        if chosen:
            bins, info = curve_bins(chosen)
            plabels = [p["label"] for p in chosen]
            presampler = Resampler(plabels)
            g, g_draws = bootstrap_means(pair_matrix(chosen, bins, "g"), plabels, presampler)
            even, even_draws = bootstrap_means(pair_matrix(chosen, bins, "g_even"), plabels, presampler)
            mid = np.array([(not i["single"]) and i["lo"] >= MID[0] - 1e-9 and i["hi"] <= MID[1] + 1e-9 for i in info])
            var = np.nanvar(g_draws, axis=0, ddof=1)
            weights = np.where(var > 0, 1.0 / var, math.nan)
            b = fitted_ratio(even[mid], g[mid], weights[mid])
            draws = [fitted_ratio(even_draws[r][mid], g_draws[r][mid], weights[mid]) for r in range(RESAMPLES)]
            lo, hi = quantiles(draws)
            report.append(("5.2 b", args.main, f"{group}: b = G_even / G, {len(chosen)} pairs", b, lo, hi,
                           verdict(lo, hi, -0.15, 0.15)))
        by_key = {}
        for p in pairs.values():
            if group in groups_of(p["group"]):
                by_key.setdefault((p["label"], p["group"], p["start_step"], p["axis"]), {})[p["hencky"]] = p
        both = [v for v in by_key.values() if len(v) == 2 and args.main in v]
        if both:
            small = min(h for h in both[0] if h != args.main)
            report.append(c_ratio([v[small] for v in both], [v[args.main] for v in both], group))
    for line in report:
        print_report_line(line)
    write_report(os.path.join(args.response_dir, "criteria_aging.csv"), report)


def print_report_line(line):
    criterion, hencky, what, value, lo, hi, result = line
    interval = f"[{lo:.4g}, {hi:.4g}]" if math.isfinite(lo) else ""
    print(f"{criterion:6s} E {hencky:<6g} {what}: {value:.4g} {interval} {result}")


def write_report(path, report):
    with open(path, "w", newline="", encoding="utf-8") as f:
        out = csv.writer(f)
        out.writerow(["criterion", "hencky", "quantity", "value", "low", "high", "verdict"])
        for line in report:
            out.writerow(line)
    print(f"written: {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    v = sub.add_parser("validate")
    v.add_argument("response_dir")
    v.add_argument("references")
    v.add_argument("--group")
    a = sub.add_parser("aging")
    a.add_argument("response_dir")
    a.add_argument("--size", type=float, required=True, help="L of the locked endpoint (motifs)")
    a.add_argument("--main", type=float, default=0.05, help="the main amplitude E")
    args = parser.parse_args()
    {"validate": validate, "aging": aging}[args.command](args)


if __name__ == "__main__":
    main()

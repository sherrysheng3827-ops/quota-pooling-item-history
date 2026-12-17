#!/usr/bin/env python3
"""Reproduce quota results from anonymized study aggregates.

Requires Python 3.10+ and NumPy. Run from the replication package, e.g.
  python quota_results.py --input source/quota.zip --horizons source/horizon/replay.csv --out results/quota
An extracted quota directory is accepted in place of the ZIP.

Gains are hits per 10,000 eligible visits. All contrasts are formed before
rounding. Full weeks and the common interior (399 visits trimmed at each
end after replay) are distinct samples. Seeded intervals are conditional
on the stored fitted scores, decisions, and cohorts. The script does not
refit models, recreate visitor identities, or reconstruct exclusion masks.
"""
from __future__ import annotations

import argparse
import csv
import io
import math
import zipfile
from datetime import date
from pathlib import Path
from statistics import NormalDist

import numpy as np

NAMES = {"E": "Electronics", "C": "Cosmetics", "R": "Retailrocket",
         "M": "Multi-category", "Y": "YOOCHOOSE", "X": "Other band",
         "A": "Cohort A", "B": "Cohort B", "AB": "Paired A and B",
         "ECRM": "Four sources"}
MONTHS = ("EF", "CF", "MF", "MM", "MA")
FORECASTS = ("zero", "last", "median", "model", "replay", "corrected")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check(actual, expected, tolerance=2e-7):
    np.testing.assert_allclose(actual, expected, atol=tolerance, rtol=0, equal_nan=False)


def parse(blob):
    def convert(x):
        try:
            return float(x)
        except (ValueError, TypeError):
            return x

    text = io.StringIO(blob.decode("utf-8-sig"), newline="")
    return [{k: convert(v) for k, v in row.items()} for row in csv.DictReader(text)]


class Files:
    """Read only the named CSV members. Do not extract or modify the archive."""
    def __init__(self, source, out):
        self.out = out
        self.out.mkdir(parents=True, exist_ok=True)
        self.source = source
        self.archive = zipfile.ZipFile(source) if source.is_file() else None

    def read(self, name):
        if self.archive is not None:
            return parse(self.archive.read(name))
        return parse((self.source / name).read_bytes())

    def write(self, name, rows):
        rows = list(rows)
        fields = list(dict.fromkeys(k for row in rows for k in row))
        with (self.out / (name + ".csv")).open("w", encoding="utf-8", newline="") as dest:
            writer = csv.DictWriter(dest, fieldnames=fields)
            writer.writeheader()
            for row in rows:
                writer.writerow({k: format(v, ".12g") if isinstance(v, (float, np.floating))
                                 else v for k, v in row.items()})


def group(rows, **where):
    return [x for x in rows if all(x[key] == value for key, value in where.items())]


def vec(rows, key):
    return np.asarray([x[key] for x in rows], dtype=float)


def lookup(rows, *keys):
    result = {tuple(r[k] for k in keys): r for r in rows}
    require(len(result) == len(rows), f"Duplicate keys: {keys}")
    return result


def paired(rows, fields):
    """Pair calendar weeks and average the two cohorts within each week."""
    index = lookup(rows, "series", "week")
    dates = sorted({row["week"] for row in rows})
    require(len(index) == 2 * len(dates), "Unbalanced paired weeks")
    return {f: np.array([(index["A", t][f] + index["B", t][f]) / 2
                         for t in dates]) for f in fields}


def weighted(rows, series, field):
    return float(np.mean([vec(group(rows, series=s), field).mean() for s in series]))


def sample_indices(n, length=4):
    rng = np.random.default_rng(12142026 + length)
    starts = rng.integers(0, n, (20000, math.ceil(n / length), 1))
    return ((starts + np.arange(length)) % n).reshape(20000, -1)[:, :n]


def interval(v, idx):
    low, high = np.quantile(v[idx].mean(axis=1), [0.025, 0.975])
    return {"mean": v.mean(), "low": low, "high": high}


def weekly_inputs(f):
    rows = f.read("review/all_weeks.csv")
    lookup(rows, "series", "week", "rate")
    require(len(rows) == 209, "Unexpected number of weekly policy comparisons")
    for x in rows:
        require(x["N"] - x["n"] == 798, "Interior sample mismatch")
        for prefix in ("full", "", "exp", "first"):
            g = [x[prefix + "A" + k] - x[prefix + "O" + k] for k in "SCP"]
            check(g, [x[prefix + "G" + k] for k in "SCP"])
            check([g[2]-g[0], g[1]-g[0], g[2]-g[1]],
                  [x[prefix + k] for k in ("H", "carry", "early")])
        for step, a, b in [("carry", "C", "S"), ("early", "P", "C")]:
            for score in "OA":
                x[step + score] = x[score + a] - x[score + b]
            check(x[step + "A"] - x[step + "O"], x[step])
        x["base"] = x["fullOP"] - x["fullOS"]
        x["combined"] = x["fullAP"] - x["fullOS"]
        x["gap"] = x["carry"] - x["early"]
    scored = group(rows, rate=10)
    index = lookup(scored, "series", "week")
    forecasts = f.read("inputs/weekly.csv") + f.read("inputs/external_weekly.csv")
    for a in f.read("tables/audit_weeks_full.csv"):
        # The original A/B holdout ledger used M/X locally.
        forecasts.append(dict(a, source={"M": "A", "X": "B"}[a["source"]]))
    for s in "ECRMYXAB":
        history = sorted(group(forecasts, source=s), key=lambda r: r["week"])
        for j, x in enumerate(history):
            require(j + 1 == x["round"], "Nonsequential forecast origins")
            if j < 4:
                continue
            y = index[s, x["week"]]
            check([x["n"], x["purchases"], x["G1"], x["G20"], x["H"]],
                  [y["N"], y["purchases"], y["fullGS"], y["fullGP"], y["fullH"]])
            for k in ("H", "G20"):
                past = vec(history[:j], k)
                fitted = vec(history[:j], k + "_model")
                check([x[k + "_" + label] for label in ("zero", "last", "median", "corrected")],
                      [0, past[-1], np.median(past), x[k + "_model"] + np.median(past - fitted)])
            for label in FORECASTS:
                y["pred_" + label] = x["H_" + label]
                y["loss_" + label] = abs(x["H_" + label] - x["H"])
            y["pred_GP"] = x["G20_corrected"]
            y["pred_GS"] = x["G20_corrected"] - x["H_corrected"]
            y["risk"] = x["risk"]
            if s in "AB":
                y["omit_first_H"] = x["commonH"]
    require(len(scored) == 129 and all("pred_GP" in x for x in scored), "Forecast join failed")
    return rows, scored


def main_table(f, rows):
    tab, source, by_week, inside, by_step = [], [], [], [], []
    for s in "ECRMYXAB":
        xs = sorted(group(rows, series=s), key=lambda x: x["week"])
        source.append(dict(series=NAMES[s], start=xs[0]["week"], end=xs[-1]["week"],
                           weeks=len(xs), eligible=int(sum(x["N"] for x in xs)),
                           purchases=int(sum(x["purchases"] for x in xs))))
        by_week.extend(dict(series=NAMES[s], week=x["week"], eligible=int(x["N"]),
                            H=x["fullH"], positive=int(x["fullH"] > 0),
                            in_Figure_S1=int(s in "ECRM"), risk=int(x["risk"]),
                            **{k: x["pred_" + k] for k in FORECASTS}) for x in xs)
    f.write("S1_eligible_visits", source)
    f.write("Figure_S1_and_forecasts", by_week)
    for s in ("E", "C", "R", "M", "ECRM", "Y", "X", "AB"):
        xs = [r for r in rows if r["series"] in s]
        if s not in ("X", "AB"):
            base, gs, gp, h, total = [weighted(rows, s, k)
                                      for k in ("base", "fullGS", "fullGP", "fullH", "combined")]
            check([base + gp, gp - gs], [total, h])
            tab.append(dict(source=NAMES[s], pooling_with_O=base, GS=gs, GP=gp, H=h,
                            positive=int(sum(x["fullH"] > 0 for x in xs)), weeks=len(xs),
                            combined=total, history_percent=100 * gp / total))
        gaps = paired(xs, ["gap"])["gap"] if s == "AB" else vec(xs, "gap")
        inside.append(dict(source=NAMES[s],
                           **{k: weighted(rows, s, k) for k in ("GS", "GC", "GP", "carry", "early", "H")},
                           carry_larger=int(sum(gaps > 0)), weeks=len(gaps)))
        for step in ("carry", "early"):
            by_step.append(dict(source=NAMES[s], change=step,
                                gain_O=weighted(rows, s, step + "O"),
                                gain_A=weighted(rows, s, step + "A"),
                                change_in_G=weighted(rows, s, step)))
    f.write("Table_1_Figure_3ab", tab)
    f.write("S10_common_interior", inside)
    f.write("S27_timing_by_score", by_step)
    check([[round(x[k], 3) for k in ("pooling_with_O", "GS", "GP", "H", "combined")]
           + [x["positive"], x["weeks"]] for x in tab],
          [[41.396, 1.784, 6.024, 4.240, 47.421, 11, 12],
           [28.788, 0.133, 1.509, 1.376, 30.297, 10, 11],
           [3.677, 0.262, 1.958, 1.696, 5.634, 10, 10],
           [55.611, 0.656, 3.647, 2.992, 59.259, 19, 20],
           [32.368, 0.709, 3.285, 2.576, 35.653, 50, 53],
           [1.019, 12.136, 18.547, 6.411, 19.566, 16, 16]])
    check([sum(x["eligible"] for x in source[:4]), source[4]["eligible"],
           inside[4]["carry_larger"]], [4303096, 5926904, 49])
    check(round(inside[0]["early"], 3), -0.065)
    print(f"Table 1 verified. Electronics early-release contrast: {inside[0]['early']:.9f}")


def calendar_signs(rows, metrics):
    """Simultaneous 95% intervals for a family of source-weighted contrasts."""
    anchor = date(2015, 1, 5)
    dates, pieces, means = [], [], []
    for s in "ECRM":
        xs = group(rows, series=s)
        v = np.column_stack([vec(xs, k) for k in metrics])
        means.append(v.mean(axis=0))
        pieces.extend((v - v.mean(axis=0)) / (4 * len(v)))
        dates.extend((date.fromisoformat(x["week"]) - anchor).days // 7 for x in xs)
    means = np.asarray(means)
    for length in (2, 4, 6):
        ids, reverse = np.unique(np.asarray(dates) // length, return_inverse=True)
        j = len(ids)
        u = np.zeros((j, len(metrics)))
        np.add.at(u, reverse, pieces)
        u *= math.sqrt(j / (j-1))
        se = np.linalg.norm(u, axis=0)
        signs = np.random.default_rng(26121403).choice([-1., 1.], (30000, j))
        cv = np.quantile(np.abs(signs @ u / se).max(axis=1), .95)
        for i, field in enumerate(metrics):
            est = means[:, i].mean()
            omit = (4 * est - means[:, i]) / 3
            yield dict(weeks=length, blocks=j, metric=field, mean=est, se=se[i], critical=cv,
                       low=est - cv * se[i], high=est + cv * se[i],
                       omit_source_min=min(omit), omit_source_max=max(omit))


def forecast_results(f, rows):
    xs = [x for x in rows if x["series"] in "ECRM"]
    for x in xs:
        for label in ("median", "zero"):
            x["vs_" + label] = x["loss_corrected"] - x["loss_" + label]
    f.write("S6_forecast_simultaneous", calendar_signs(xs, ["vs_median", "vs_zero"]))
    f.write("section_S6_timing_simultaneous", calendar_signs(xs, ["carry", "early", "gap"]))
    fees = []
    for fee in (1.0, 2.0, 2.5, 3.0, 4.0):
        s, p = (vec(xs, k) > fee for k in ("fullGS", "fullGP"))
        predict = (vec(xs, "pred_GP") > fee) & (vec(xs, "pred_GS") <= fee)
        fees.append(dict(fee=fee, both=sum(s & p), S_only=sum(s & ~p), P_only=sum(p & ~s),
                         neither=sum(~s & ~p), predicted_P_only=sum(predict),
                         correct_P_only=sum(predict & p & ~s)))
    f.write("S7_fee_counts", fees)
    results = []
    for s in ("ECRM", "X", "Y", "AB"):
        results.append(dict(series=NAMES[s],
                            **{k: weighted(rows, s, "loss_" + k) for k in FORECASTS}))
    f.write("S8_forecast_MAE", results)
    check([[round(r[k], 3) for k in FORECASTS] for r in results],
          [[2.641, 1.828, 1.712, 1.661, 1.507, 1.284], [2.599, 2.299, 1.835, 1.818, 1.589, 1.591],
           [6.411, 1.742, 1.882, 3.684, 1.900, 1.637], [3.208, 2.554, 1.784, 1.518, 1.992, 1.543]])
    negative = [x for x in xs if x["fullH"] < 0]
    misses = sum(x["pred_corrected"] > 0 for x in negative)
    require(len(negative) == misses == 3 and all(x["pred_" + k] > 0 for x in negative
                                                for k in FORECASTS[1:]), "Negative week check failed")
    y = sorted(group(rows, series="Y"), key=lambda x: x["week"])
    ab = paired([x for x in rows if x["series"] in "AB"], ["loss_corrected", "loss_median"])
    mae_diff = interval(ab["loss_corrected"] - ab["loss_median"], sample_indices(20))
    check([round(mae_diff[k], 3) for k in ("low", "high")], [-.501, .044])
    f.write("S4_S9_sensitivity", [
        dict(panel="Four sources", weighted_by_visits=np.average(vec(xs, "fullH"), weights=vec(xs, "N")),
             unflagged_H=weighted(group(xs, risk=0), "ECRM", "fullH"),
             flagged_weeks=int(sum(vec(xs, "risk"))), negative_weeks=len(negative),
             negative_weeks_with_positive_corrected_prediction=misses),
        dict(panel="YOOCHOOSE", weighted_by_visits=np.average(vec(y, "fullH"), weights=vec(y, "N")),
             corrected_wins=sum(vec(y, "loss_corrected") < vec(y, "loss_median")),
             corrected_excluding_first=vec(y[1:], "loss_corrected").mean(),
             median_excluding_first=vec(y[1:], "loss_median").mean()),
        dict(panel="A/B corrected minus median MAE", **mae_diff)])

def confidence_results(f, rows):
    xs = [x for x in rows if x["series"] in "AB"]
    check([sum(vec(xs, k)) for k in ("N", "n", "purchases")], [1954458, 1922538, 103811])
    metrics = ["fullH", "omit_first_H", "H", "carry", "early"]
    steps = ["GS", "GC", "GP", "carry", "early", "H"]
    fields = metrics + ["GS", "GC", "GP", "fullGS", "fullGP", "risk", "AoverF"] + [
        "exp" + k for k in steps]
    p = paired(xs, fields)
    idx = sample_indices(20)
    s4, s15 = [], []
    for k in metrics:
        v = p[k]
        s4.append(dict(metric=k, A=weighted(xs, "A", k), B=weighted(xs, "B", k),
                       **interval(v, idx), positive=sum(v > 0), unflagged=v[p["risk"] == 0].mean()))
    f.write("S4_paired_intervals", s4)
    for s in ("A", "B", "AB"):
        v = p["fullH"] if s == "AB" else vec(sorted(group(xs, series=s), key=lambda x: x["week"]), "fullH")
        deleted = [np.delete(v, np.arange(j, j + 4)).mean() for j in range(17)]
        for b in (2, 4, 6):
            s15.append(dict(series=NAMES[s], block_weeks=b, GS=weighted(xs, s, "fullGS"),
                            GP=weighted(xs, s, "fullGP"), **interval(v, sample_indices(20, b)),
                            positive=sum(v > 0), drop4_low=min(deleted), drop4_high=max(deleted)))
    f.write("S15_full_week_intervals", s15)
    f.write("S5_model_replay", [dict(metric=k, model=p["exp" + k].mean(), replay=p[k].mean(),
                                    difference=(p["exp" + k] - p[k]).mean(), positive=sum(p[k] > 0))
                                for k in steps])
    denominators = p["H"][idx].mean(axis=1)
    require(np.min(denominators) > 0, "Nonpositive carryover share denominator")
    ratios = p["carry"][idx].mean(axis=1) / denominators
    share = p["carry"].mean() / p["H"].mean()
    check([round(share * 100, 1), sum(p["carry"] > p["early"])], [82.3, 19])
    f.write("Figure_3c", [
        dict(GS=p["GS"].mean(), GC=p["GC"].mean(), GP=p["GP"].mean(), carry=p["carry"].mean(),
             early=p["early"].mean(), H=p["H"].mean(), carry_share=share,
             share_low=np.quantile(ratios, .025), share_high=np.quantile(ratios, .975),
             carry_larger_weeks=sum(p["carry"] > p["early"]),
             model_carry_larger_weeks=sum(p["expcarry"] > p["expearly"]))])
    f.write("S3_carry_minus_early", [interval(p["carry"] - p["early"], idx)])
    # The archive contains centered cluster sums of squares, not individual keys.
    # Rebuild standard errors from those sufficient statistics. Concentration
    # and deletion diagnostics are carried through from the archived summaries.
    clusters, f3d = [], [dict(method="paired_four_week_blocks", **interval(p["carry"], idx))]
    for x in f.read("review/cluster.csv"):
        j = int(x["groups"])
        se = math.sqrt(x["sumsq"] * j / (j-1))
        critical = NormalDist().inv_cdf(.975)
        center = p["fullH" if x["support"] == "full" else x["metric"]].mean()
        ci = dict(mean=center, low=center-critical*se, high=center+critical*se)
        check([center, se, ci["low"], ci["high"]], [x[k] for k in ("mean", "se", "low", "high")])
        clusters.append(dict(sample=x["support"], cluster=x["key"], metric=x["metric"],
                             groups=j, se=se, **ci,
                             **{"archived_" + k: x[k] for k in ("top5", "effective", "drop5", "drop20")}))
        if x["metric"] == "carry":
            f3d.append(dict(method=x["key"] + "_cluster", **ci))
    f.write("S12_cluster_intervals", clusters)
    f3d = [next(row for row in f3d if row["method"] == m)
           for m in ("paired_four_week_blocks", "user_cluster", "item_cluster")]
    f.write("Figure_3d", f3d)
    check([[round(row[k], 3) for k in ("mean", "low", "high")] for row in f3d],
          [[2.633, 2.137, 3.052], [2.633, 2.222, 3.044], [2.633, -.046, 5.312]])
    check([[round(row[k], 3) for k in ("mean", "low", "high")] for row in s4],
          [[3.174, 2.522, 3.772], [3.193, 2.546, 3.787], [3.201, 2.547, 3.796],
           [2.633, 2.137, 3.052], [.568, .353, .853]])
    print("Figure 3c/d verified. Full-week H and interior H:", p["fullH"].mean(), p["H"].mean())


def phases(f, rows):
    output = []
    xs = [x for x in rows if x["series"] in "AB"]
    lookup_phase = {(s, week): f.read(f"review/{s}_{week}_phase.csv")
                    for s, week in sorted({(x["series"], x["week"]) for x in xs})}
    for rate in (5, 10, 20):
        by_rate = group(xs, rate=rate)
        estimates = []
        for x in by_rate:
            r = sorted(group(lookup_phase[x["series"], x["week"]], rate=rate), key=lambda a: a["phase"])
            check(vec(r, "phase"), np.arange(200))
            check([vec(r, k).mean() for k in "SCP"], [x["G" + k] for k in "SCP"])
            estimates.append(vec(r, "P") - vec(r, "S"))
        h = np.mean(estimates, axis=0)
        check(h.mean(), vec(by_rate, "H").mean())
        output.append(dict(rate=rate, visits_per_release=100 // rate,
                           carry=vec(by_rate, "carry").mean(), early=vec(by_rate, "early").mean(),
                           H=h.mean(), min_H=h.min(), max_H=h.max(), positive=sum(h > 0),
                           immediate_release=vec(by_rate, "firstH").mean()))
    check([x["positive"] for x in output], [166, 200, 200])
    f.write("S11_release_phases", output)


def coverage(f, rows):
    listed = group(f.read("review/past_item.csv"), size=5)
    switch = f.read("review/switch.csv")
    index = lookup([x for x in rows if x["series"] in "AB"], "series", "week")
    for x in switch:
        y = index[x["series"], x["week"]]
        check([x["AS"], x["AP"], x["AH"], x["n"]], [y[k] for k in ("fullGS", "fullGP", "fullH", "N")])
    idx = sample_indices(16)
    tab = []
    for rule in ("influence", "other", "frequency"):
        a = paired(group(listed, rule=rule), ["share", "HTop", "H"])
        b = paired(group(switch, rule=rule, gate="only"), ["share", "H", "S", "P", "AS", "AP"])
        c = paired(group(switch, rule=rule, gate="except"), ["H"])
        check(a["share"], b["share"])
        tab.append(dict(ranking=rule, visit_share=a["share"].mean(), recorded=a["HTop"].mean(),
                        **interval(b["H"], idx), others_only=c["H"].mean(), full=a["H"].mean()))
        if rule == "influence":
            ds, dp = b["AS"] - b["S"], b["AP"] - b["P"]
            check(dp - ds, a["H"] - b["H"])
            f.write("S7_extension", [dict(metric=name, **interval(v, idx))
                                     for name, v in [("S", ds), ("P", dp), ("P_minus_S", dp-ds)]])
            check([round(np.mean(v), 3) for v in [ds, dp, dp-ds]], [.278, 2.493, 2.215])
            ratios = []
            for mode, v in (("recorded", a["HTop"]), ("listed_replay", b["H"])):
                draws = v[idx].mean(axis=1) / a["H"][idx].mean(axis=1)
                ratios.append(dict(approach=mode, ratio=v.mean()/a["H"].mean(),
                                   low=np.quantile(draws, .025), high=np.quantile(draws, .975)))
            f.write("S7_accounting_ratios", ratios)
    f.write("S13_restricted_scores", tab)


def monthly(f):
    daily = [x for x in f.read("inputs/daily.csv") if x["key"] in MONTHS]
    contrasts = lookup(f.read("inputs/contrasts.csv"), "key", "test")
    variance = lookup(f.read("inputs/item_variance.csv"), "key", "contrast")
    support = lookup(f.read("inputs/support.csv"), "key", "sub")
    turnover = lookup(f.read("inputs/turnover.csv"), "key", "rule", "b")
    shuffle = f.read("inputs/permuted.csv")
    days = np.unique(vec(daily, "day"))
    # Share the same random sign for a given calendar date across all contrasts.
    signs = np.random.default_rng(261214).choice([-1., 1.], (30000, len(days)))
    max_abs = np.zeros(len(signs))
    estimates = {}
    for sample in MONTHS:
        ys = sorted(group(daily, key=sample), key=lambda x: x["day"])
        n, m = vec(ys, "n"), len(ys)
        for term in ("H", "AminusS"):
            q = vec(ys, term)
            estimate = q.sum() * 10000 / n.sum()
            u = (q - n * q.sum() / n.sum()) * 10000 / n.sum() * math.sqrt(m / (m-1))
            se = np.linalg.norm(u)
            ref = contrasts[sample, term]
            check([estimate, se], [ref["estimate"], ref["day"]])
            z = signs[:, np.searchsorted(days, vec(ys, "day"))] @ u / se
            max_abs = np.maximum(max_abs, np.abs(z))
            estimates[sample, term] = estimate, se
    critical = np.quantile(max_abs, .95)
    ci, s2, s3, s14 = [], [], [], []
    for (sample, term), (estimate, se) in estimates.items():
        ref, it = contrasts[sample, term], variance[sample, term]
        # Item standard errors are supplied. Two-sided Bonferroni, ten estimates.
        hw = NormalDist().inv_cdf(1 - .05 / (2 * len(estimates))) * it["itemSE"]
        row = dict(key=sample, contrast=term, estimate=estimate, critical=critical,
                   date_low=estimate-critical*se, date_high=estimate+critical*se,
                   item_low=estimate-hw, item_high=estimate+hw)
        check([row[k] for k in ("date_low", "date_high", "item_low", "item_high")],
              [ref["lo"], ref["hi"], it["lo"], it["hi"]])
        ci.append(row)
    f.write("S2_S9_simultaneous_monthly_intervals", ci)
    for sample in MONTHS:
        low, mid, high = [turnover[sample, "A", k] for k in (1, 5, 20)]
        gain = high["gain"] - low["gain"]
        volume = (high["mass"]-low["mass"]) * (high["spread"]+low["spread"]) / 2
        gap = (high["spread"]-low["spread"]) * (high["mass"]+low["mass"]) / 2
        fill = high["fill"]-low["fill"]
        check(gain, volume+gap+fill)
        check(gain, estimates[sample, "H"][0])
        s2.append(dict(key=sample, S=low["gain"], five_per_fifty=mid["gain"], P=high["gain"],
                       H=gain, volume=volume, rate_gap=gap, fill=fill))
        a = next(x for x in ci if x["key"] == sample and x["contrast"] == "AminusS")
        h = next(x for x in ci if x["key"] == sample and x["contrast"] == "H")
        chosen = contrasts[sample, "AminusS"]["simple"]
        check(a["estimate"], high["gain"]-turnover[sample, chosen, 20]["gain"])
        s3.append(dict(key=sample,
                       **{"H_" + k: turnover[sample, k, 20]["gain"] - turnover[sample, k, 1]["gain"]
                          for k in "FIA"}, archived_interior_H=support[sample, "interior"]["H"],
                       pick=chosen, A_minus_pick=a["estimate"], date_low=a["date_low"], date_high=a["date_high"]))
        s14.append(dict(visits=int(low["n"]), **h,
                        shuffle_H=vec(group(shuffle, key=sample), "H").mean()))
    f.write("S2_monthly_decomposition", s2)
    f.write("S3_monthly_choices", s3)
    f.write("S14_monthly_H", s14)

def model(f):
    """The S5/S10 common-top case. Apply the coarse cutoff to the updated stock."""
    s9, s16 = [], []
    for p in (.05, .15):
        coarse = np.array([.005, .05, .05, .15])
        rich = np.array([.005, .02, .08, .15])
        weights = np.array([.60-p, .20, .20, p])
        for n in (10, 50, 200):
            k = n // 10
            v0, v1, fixed = np.zeros((3, k+1))
            for _ in range(n):
                z = v0[1:] - v0[:-1]
                fixed[1:] = weights @ np.where(rich[:, None] > z, rich[:, None]+fixed[:-1], fixed[1:])
                v0[1:] = weights @ np.maximum(coarse[:, None] + v0[:-1], v0[1:])
                v1[1:] = weights @ np.maximum(rich[:, None] + v1[:-1], v1[1:])
                require(np.all(v0 <= fixed+1e-10) and np.all(fixed <= v1+1e-10), "Policy bound failed")
            shortfall = sum((k-j)*math.comb(n, j)*p**j*(1-p)**(n-j) for j in range(k))
            upper = .075 * shortfall * 10000 / n
            lower = (fixed[k]-v0[k]) * 10000 / n
            exact = (v1[k]-v0[k]) * 10000 / n
            require(exact <= upper+1e-8, "Common-top bound failed")
            s9.append(dict(p=p, visits=n, slots=k, shortfall=shortfall, upper=upper,
                           exact=exact, limit=300*max(.1-p, 0)))
            if n == 10:
                short = exact
            if n == 200:
                s16.append(dict(p=p, short_gain=short, pool_lower=lower, pool_exact=exact,
                                pool_upper=upper, change_lower=lower-short, change_upper=upper-short))
    check([[round(row[k], 4) for k in ("pool_lower", "pool_exact", "pool_upper")]
           for row in s16], [[11.0211, 14.3146, 37.5073], [.0166, .0292, .1173]])
    f.write("S9_model_bounds", s9)
    f.write("S16_sign_bounds", s16)


def horizons(f, rows, path):
    data = [dict(x, series=x["cohort"]) for x in parse(path.read_bytes())]
    require(len(data) == 1200, "Use the 1,200-row horizon replay file from source/horizon")
    fields = ["GS", "GC", "GP", "H", "carry", "early"]
    standard = lookup(rows, "series", "week", "rate")
    for x in data:
        s, c, p = [x["A"+b] - x["O"+b] for b in "SCP"]
        check([s, c, p, p-s, c-s, p-c], [x[k] for k in fields])
        if x["L"] == 200:
            z = standard[x["cohort"], x["week"], x["rate"]]
            check([x[k] for k in fields], [z[k] for k in fields])
    idx = sample_indices(20)
    records = []
    for rate in (5, 10, 20):
        for length in range(20, 201, 20):
            xs = group(data, rate=rate, L=length)
            require(len(xs) == 40 and sum(vec(xs, "n")) == 1922538, "Horizon support mismatch")
            m = paired(xs, fields)
            row = dict(rate=rate, visits=length, slots=rate*length // 100)
            for k in fields:
                vals = interval(m[k], idx)
                row[k] = vals["mean"]
                row[k+"_low"], row[k+"_high"] = vals["low"], vals["high"]
            records.append(row)
    f.write("Figure_S2_all_horizons", records)
    subset = [x for x in records if x["visits"] in (20, 100, 200)]
    f.write("S28_selected_horizons", subset)
    check([[round(x[k], 3) for k in ("H", "H_low", "H_high", "early", "early_low", "early_high")]
           for x in subset],
          [[0., 0., 0., 0., 0., 0.], [.198,.091,.322,-.061,-.163,.039],
           [.210,.130,.293,-.100,-.209,.014], [.329,.184,.493,-.195,-.301,-.108],
           [2.337,1.753,2.877,.425,.222,.655], [3.201,2.547,3.796,.568,.353,.853],
           [3.604,2.932,4.254,1.281,.949,1.631], [5.133,4.015,6.510,1.039,.792,1.355],
           [5.415,4.170,6.909,.832,.570,1.120]])
    print("Figure S2 and Table S28 verified for 30 horizons and rates.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="quota.zip or its extracted root")
    parser.add_argument("--horizons", type=Path, help="1,200-row horizon replay CSV for S19")
    parser.add_argument("--out", type=Path, required=True, help="Output directory for CSV tables")
    args = parser.parse_args()
    f = Files(args.input, args.out)
    try:
        raw, scored = weekly_inputs(f)
        main_table(f, scored)
        forecast_results(f, scored)
        confidence_results(f, scored)
        phases(f, raw)
        coverage(f, scored)
        monthly(f)
        model(f)
        if args.horizons:
            horizons(f, raw, args.horizons)
        else:
            print("S19 skipped. Supply --horizons to reproduce the horizon comparison.")
        print("Quota calculations completed.")
    finally:
        if f.archive is not None:
            f.archive.close()


if __name__ == "__main__":
    main()


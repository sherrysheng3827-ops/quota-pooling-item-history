"""Rebuild the numerical panels of Table 2, Figure 4 and Supporting Tables S17-S28.

Usage: python composition.py --input source --out results/composition
Python 3.9+, NumPy. No network, model training or private event-level data required.

Composition results use week-level inputs. The CI for the prespecified contrast
is simultaneous only in Figure 4c, S19 and S24, not in the sensitivity table S25.
The latter also uses archived conditional standard errors. Customer and item
contributions, membership exclusions and policy fits require the source panels.
Fractions (0.05 = 5%) are distinguished from percentages in column names.
Gains are hits per 10,000 eligible visits. Quantities per pooled cycle and the
slope per additional slot of shortfall are labelled separately.
"""
import argparse
import csv
import io
import math
import zipfile
from functools import lru_cache
from pathlib import Path

import numpy as np

FAMILY = ("loH", "hiH", "D", "realbH")
COHORTS = ("DF", "A", "B", "M", "X", "E", "R", "C", "Y")
POINTWISE = (0.025, 0.975)
BONFERRONI = (0.025 / 4, 1 - 0.025 / 4)


def check(condition, label):
    if not condition:
        raise ValueError("Validation failed: " + label)


def equal(actual, target, label, tol=1e-7):
    np.testing.assert_allclose(actual, target, atol=tol, rtol=0, equal_nan=False,
                               err_msg=label)


def read_csv(root, name):
    """Read an aggregate file within source/, a nested ZIP or its expanded folder."""
    if ".zip/" in name:
        archive, member = name.split(".zip/", 1)
        path = root / (archive + ".zip")
        if path.exists():
            with zipfile.ZipFile(path) as z:
                buf = z.read(member)
        else:
            buf = (root / archive / member).read_bytes()
    else:
        buf = (root / name).read_bytes()
    rows = list(csv.DictReader(io.StringIO(buf.decode("utf-8-sig"), newline=None)))
    check(rows and None not in rows[0], "CSV schema: " + name)
    return rows


def write(out, name, header, rows):
    fields = header.split()
    with (out / (name + ".csv")).open("w", encoding="utf-8", newline="") as fh:
        fh_csv = csv.writer(fh, lineterminator="\n")
        fh_csv.writerow(fields)
        for row in rows:
            check(len(row) == len(fields), "output schema: " + name)
            fh_csv.writerow([format(v, ".13g") if isinstance(v, (float, np.floating))
                             else v for v in row])


def index(rows, *cols):
    keyed = {tuple(r[c] for c in cols): r for r in rows}
    check(len(keyed) == len(rows), "unique keys " + str(cols))
    return keyed


def select(rows, names):
    return [r for r in rows if r["group"] in names]


def col(rows, name):
    values = np.array([float(r[name]) for r in rows])
    check(np.isfinite(values).all(), name + " is finite")
    return values


def pair(rows, groups, fields):
    """Pair by calendar week, with equal cohort weights before any resampling."""
    keyed = index(rows, "group", "week")
    weeks = sorted({r["week"] for r in rows})
    check(len(rows) == len(weeks) * len(groups), "complete weeks: " + groups)
    data = [col([keyed[g, w] for w in weeks for g in groups], field)
            for field in fields]
    return np.column_stack(data).reshape(len(weeks), len(groups), -1).mean(axis=1)


@lru_cache(maxsize=20)
def weights(n, length, draws, seed):
    """Circular starts are sampled independently. Truncate only the last block."""
    start = np.random.default_rng(seed).integers(n, size=(draws, math.ceil(n / length)))
    ids = ((start[:, :, None] + np.arange(length)) % n).reshape(draws, -1)[:, :n]
    freq = np.zeros((draws, n))
    np.add.at(freq, (np.arange(draws)[:, None], ids), 1)
    check(np.all(freq.sum(axis=1) == n), "block length")
    return freq / n


def resample(x, length=4, timing=False):
    draws, seed = (20000, 12142030) if timing else (30000, 20261215)
    return weights(len(x), length, draws, seed) @ x


def ci(draws, family=False):
    return np.quantile(draws, BONFERRONI if family else POINTWISE, axis=0)


def groups_and_sensitivity(root, out, new, old):
    """S11-S13. The chronological slope input is an archived cohort-week fit."""
    exact = index(new + old, "group", "week")
    errs = []
    for r in read_csv(root, "weekly_audit.csv"):
        if r["arm"] not in ("low", "high"):
            continue
        ref_row = exact[r["group"], r["week"]]
        prefix = ("" if r["basis"] == "joint" else "single") + r["arm"][:2]
        for measure in ("SPH" if r["basis"] == "joint" else "H"):
            errs.append(abs(float(r["A" + measure]) - float(ref_row[prefix + measure])))
    check(len(errs) == 408 and max(errs) < 1e-6, "408 aggregate comparisons in S17")
    print("S17: 408 archived comparisons, maximum absolute difference %.3g" % max(errs))
    by_cohort, earlier = [], []
    for group in ("D", "F") + COHORTS[1:]:
        rows = select(new if group in "DF" else old, group)
        equal(col(rows, "loH") - col(rows, "hiH"), col(rows, "D"), "Delta")
        equal(col(rows, "DP") - col(rows, "DS"), col(rows, "D"), "schedule contrast")
        equal(col(rows, "realbP") - col(rows, "realbS"), col(rows, "realbH"), "order slope")
        vals = [col(rows, field).mean() for field in ("loH", "hiH", "D")]
        if group in "DF":
            check(len(rows) == 20, "D and F calendar")
            by_cohort.append([group, *[int(col(rows, fld).sum())
                                       for fld in ("n", "purchases", "realblocks")],
                              100 * col(rows, "hiActual").mean(), *vals])
        else:
            earlier.append([group, len(rows), *vals, int((col(rows, "D") > 0).sum()),
                            col(rows, "realbH").mean()])
    write(out, "Table_S17", "cohort visits purchases cycles share_pct H_05 H_15 delta", by_cohort)
    write(out, "Table_S20", "series weeks H_05 H_15 delta positive_weeks slope_per_slot", earlier)
    check(col(new, "n").sum() == 1946830 and col(new, "realblocks").sum() == 9715,
          "D and F visits and cycles")
    equal(np.dot(col(new, "realcovered"), col(new, "realblocks")), 1380, "filled cycles")
    equal(col(new, "n") // 200, col(new, "realblocks"), "complete 200-visit blocks")
    check(round(100 * col(new, "hiActual").mean(), 2) == 7.44, "D and F observed high share")
    check(round(100 * col(new, "hitrate").mean(), 1) == 35.0 and
          round(100 * col(new, "otherrate").mean(), 1) == 2.9, "D and F purchase rates")
    cluster = index(read_csv(root, "composition.zip/results/clusters.csv"), "unit", "metric")
    for (unit, metric), c in cluster.items():
        check(int(c["n"]) == {"item": 129704, "user": 598018}[unit], "cluster count")
        equal(float(c["estimate"]), col(new, metric).mean(), "S13 cluster mean")
        limits = float(c["estimate"]) + np.array([-1.959964, 1.959964]) * float(c["se"])
        equal(limits, [float(c["lo"]), float(c["hi"])], "S13 conditional limits")

    nested = []
    for cohort in ("D", "F", "DF"):
        rows = select(new, cohort)
        shortfall = sum((20 - j) * math.comb(200, j) * .15**j * .85**(200 - j)
                        for j in range(20))
        b = col(rows, "nestloboundP")
        u = (col(rows, "nestupper") - col(rows, "nestlower")) * shortfall * 50
        equal(u, col(rows, "nesthicap"), "nested upper bound")
        g = col(rows, "nestlomodelS") - col(rows, "nesthimodelS")
        bound = b - u - g
        fitted, test = col(rows, "nestmodelD"), col(rows, "nestD")
        check(np.all(col(rows, "nestordered") == 1) and np.all(bound > 0) and
              np.all(fitted >= bound - 1e-7), "nested diagnostic (3)")
        nested.append([cohort, *[a.mean() for a in (b, u, g, bound, fitted, test)],
                       int((test > 0).sum()), len(test)])
    write(out, "Table_S18", "cohort B1 U2 g1_minus_g2 lower_limit fitted_delta next_delta "
          "positive_cohort_weeks cohort_weeks", nested)
    check(nested[-1][-2:] == [34, 40], "nested diagnostic counts")
    certs = read_csv(root, "composition.zip/results/earlier_nested.csv")
    signs = [float(r["hiH"]) for r in certs if r["group"] == "E" and int(r["hinegative"])]
    equal(np.round(sorted(signs), 3), [-.121, .015], "S12 electronics estimates")
    check((col(new, "nesthinegative") == 0).all(), "S12 higher-share diagnostic")
    extra = ("DP", "DS", "UD", "resetD", "fixD", "singleD", "nullD", "offsetbH",
             "nestD", "nestloH", "nesthiH")
    fields = FAMILY + extra
    panel = pair(new, "DF", fields)
    ref = index(read_csv(root, "composition.zip/results/intervals.csv"), "metric", "block")
    sensitivity, ancillary = [], []
    stats = {}
    for length in (2, 4, 6):
        boot = resample(panel, length)
        pointwise, adjusted = ci(boot), ci(boot[:, :4], True)
        for j, field in enumerate(fields):
            x = panel[:, j]
            z = ref[field, str(length)]
            equal([x.mean(), *pointwise[:, j]], [float(z[k]) for k in ("estimate", "lower95", "upper95")],
                  "composition pointwise " + field)
            if length == 4 and field == "nestD":
                equal(np.round(pointwise[:, j], 3), [.995, 1.745], "S12 pointwise interval")
            if j < 4:
                interval = adjusted[:, j]
                equal(interval, [float(z["lowerFamily"]), float(z["upperFamily"])],
                      "simultaneous " + field)
                drop = [(x.sum() - x[i:i+4].sum()) / 16 for i in range(17)]
                equal([min(drop), max(drop)], [float(z["drop4min"]), float(z["drop4max"])],
                      "drop four consecutive weeks")
                sensitivity.append([field, length, x.mean(), *interval, min(drop), max(drop)])
                stats[field, length] = x.mean(), *interval
            ancillary.append([field, length, x.mean(), *pointwise[:, j]])
    write(out, "Table_S19", "metric block_weeks estimate simultaneous_lo simultaneous_hi "
          "drop4_min drop4_max", sensitivity)
    write(out, "S12_S13_pointwise", "metric block_weeks estimate pointwise_lo pointwise_hi", ancillary)
    # S24 counts selections outside the jointly high stratum under O, not purchases.
    slots = read_csv(root, "composition.zip/results/new_slots.csv")
    equal(col(slots, "Dhigh").mean() + col(slots, "Dother").mean(),
          stats["D", 4][0], "slot contribution accounting")
    results = []
    for arm, outcome in (("lo", "loH"), ("hi", "hiH"), ("difference", "D")):
        if outcome == "D":
            gs, gp = col(new, "DS").mean(), col(new, "DP").mean()
            other = col(slots, "loPOopen").mean() - col(slots, "hiPOopen").mean()
        else:
            gs, gp = col(new, arm + "S").mean(), col(new, arm + "P").mean()
            other = col(slots, arm + "POopen").mean()
        equal(gp - gs, stats[outcome, 4][0], "S24 accounting")
        results.append([arm, gs, gp, *stats[outcome, 4], other])
    write(out, "Table_S24", "arm GS GP H_or_delta simultaneous_lo simultaneous_hi "
          "other_visits_per_20", results)
    print("S19 simultaneous slopes for blocks of 2, 4, 6 weeks:",
          [tuple(round(float(v), 3) for v in stats["realbH", length]) for length in (2, 4, 6)])
    return stats


def state_check(root, out):
    """S15. Compare cutoff tables at identical states, respecting the sign of Delta."""
    states = read_csv(root, "state_week.csv")
    check(len(states) == 676, "complete same-state records")
    equal(col(states, "held"), col(states, "direct") - col(states, "opportunity"), "net gain")
    equal(col(states, "held") + col(states, "reset"), col(states, "gain"), "reset accounting")
    ref = index(read_csv(root, "state_intervals.csv"), "series", "block", "metric")
    levels, changes = [], []
    for series in COHORTS:
        selected = select(states, series)
        panel = {}
        for p in (0.05, 0.15):
            for rule in ("S", "P"):
                sub = [r for r in selected if float(r["share"]) == p and r["rule"] == rule]
                panel[p, rule] = pair(sub, series, ("changes", "high_changes", "high_net",
                                                  "held", "gain", "alt_held"))
            s, pooled = panel[p, "S"], panel[p, "P"]
            diff = pooled - s
            if series in ("DF", "C"):
                levels.append([series, p, s[:, 0].mean(), pooled[:, 0].mean(), pooled[:, 1].mean(),
                               diff[:, 2].mean(), (diff[:, 3] - diff[:, 2]).mean(), diff[:, 3].mean()])
        x = (panel[.05, "P"] - panel[.05, "S"]) - (panel[.15, "P"] - panel[.15, "S"])
        high, held, full, alt = x[:, 2:].T
        values = np.column_stack((high, held - high, held, full - held, full, alt))
        intervals = ci(resample(values))
        for j, metric in enumerate(("dHighNet", "dOtherNet", "dB", "dReset", "dFull", "dAltB")):
            rec = ref[series, "4", metric]
            equal([values[:, j].mean(), *intervals[:, j]],
                  [float(rec[k]) for k in ("estimate", "lower", "upper")], "S23 " + metric)
        changes.append([series, *values.mean(axis=0), *intervals[:, 2], *intervals[:, 5]])
    write(out, "Table_S22", "series share all_S all_P high_P high_gain other_gain total", levels)
    write(out, "Table_S23", "series high other O_table reset full_delta A_table "
          "O_pointwise_lo O_pointwise_hi A_pointwise_lo A_pointwise_hi", changes)


def table2_and_figure4(root, out, stats):
    """Reproduce all four contrasts, two curves and S25-S26 at full precision."""
    audit = read_csv(root, "weekly_audit.csv")
    keyed = index(audit, "group", "week", "basis", "arm")
    check(len(keyed) == 51 * 19, "panel dimensions")
    for score in ("A", "outside", "inside"):
        equal(col(audit, score + "P") - col(audit, score + "S"), col(audit, score + "H"),
              "H = G(P) - G(S)")
    score_diag = read_csv(root, "score_check.csv")
    check(len(index(score_diag, "group", "week")) == 51, "separation records")
    for score in ("O", "A"):
        check((col(score_diag, "separated_" + score) == 0).all(), "score separation")
    grid = index(read_csv(root, "grid.csv"), "group", "arm")
    audit_ref = index(read_csv(root, "audit_summary.csv"), "sample", "basis", "start",
                      "end", "block", "metric")
    clusters = index(read_csv(root, "cluster_check.csv"), "series", "contrast")
    estimates, curves, contrasts, weekly, hybrid, sensitivity = [], [], [], [], [], []
    for series in ("DF", "C"):
        panel = select(audit, series)
        joint = [r for r in panel if r["basis"] == "joint"]
        observed = col([r for r in joint if r["arm"] == "low"], "observed")
        arms = sorted({r["arm"]: float(r["p"]) for r in joint}.items(), key=lambda s: s[1])
        check(len(arms) == 17, "Figure 4 abscissae")
        values = {}
        for basis, arm_list in (("joint", arms), ("onlyO", [("low", .05), ("high", .15)])):
            for arm, p in arm_list:
                arm_rows = [r for r in panel if r["basis"] == basis and r["arm"] == arm]
                equal(col(arm_rows, "p"), p, "share is fixed across weeks")
                mat = pair(arm_rows, series, ("AH", "outsideH", "AS", "AP", "insideH"))
                check(len(mat) == (20 if series == "DF" else 11), "paired calendar")
                values[basis, arm] = mat
                if basis == "joint":
                    record = grid[series, arm]
                    mu = mat.mean(axis=0)
                    equal([p, mu[0], mu[1], mu[4]],
                          [float(record[k]) for k in ("p", "AH", "outsideH", "insideH")],
                          "Figure 4 grid")
                    curves.append([series, arm, p, mu[0], mu[1], *ci(resample(mat[:, 0])),
                                   mu[2], mu[3], observed.min(), observed.max()])
        for basis, lower, upper in (("joint", "low", "high"), ("joint", "left", "right"),
                                    ("joint", "q25", "q75"), ("onlyO", "low", "high")):
            x, y = values[basis, lower], values[basis, upper]
            delta, hybrid_delta = (x[:, :2] - y[:, :2]).T
            vec = np.column_stack([delta, hybrid_delta, delta - hybrid_delta])
            reference = audit_ref[series, basis, lower, upper, "4", "AD"]
            shares = [float(reference["p1"]), float(reference["p2"])]
            if basis == "joint":
                equal(shares, [dict(arms)[lower], dict(arms)[upper]], "grid share")
                if lower == "q25":
                    equal(shares, np.quantile(observed, [.25, .75]), "empirical quartiles")
            for length in (2, 6, 4):
                boot = resample(vec, length)
                p_ci = ci(boot)
                for j, metric in enumerate(("AD", "outsideD", "onHigh")):
                    record = audit_ref[series, basis, lower, upper, str(length), metric]
                    equal([vec[:, j].mean(), *p_ci[:, j]],
                          [float(record[k]) for k in ("mean", "l", "u")], "audit " + metric)
                    check(int((vec[:, j] > 0).sum()) == int(record["positive"]), "positive weeks")
                sensitivity.append([series, basis, *shares, length, delta.mean(), *p_ci[:, 0]])
            # Final iteration is the four-week specification. Only one plotted row is planned.
            planned = series == "DF" and basis == "joint" and lower == "low"
            if lower != "q25":
                hybrid.append([series, basis, *shares, *vec.mean(axis=0), *p_ci[:, 2]])
            if basis == "onlyO":
                continue
            # These item intervals use stored SEs conditional on the fitted policies.
            item = clusters[series, lower]
            equal(delta.mean(), float(item["estimate"]), "item-cluster point estimate")
            item_ci = delta.mean() + np.array([-1.959964, 1.959964]) * float(item["se"])
            equal(item_ci, [float(item["low"]), float(item["high"])], "item-cluster interval")
            weekly.append([series, *shares, delta.mean(), *p_ci[:, 0],
                           *item_ci, 100 * float(item["top5variance"])])
            if lower == "q25":
                continue
            shown = ci(boot[:, 0], family=planned)
            if planned:
                equal([delta.mean(), *shown], stats["D", 4], "S19 vs Figure 4c")
            estimates.append([series, *shares, x[:, 0].mean(), y[:, 0].mean(), delta.mean(),
                              hybrid_delta.mean(), int((delta > 0).sum()), len(delta)])
            contrasts.append([series, *shares, delta.mean(), *shown,
                              "simultaneous" if planned else "pointwise"])
    write(out, "Table_2", "series share_low share_high H_low H_high delta hybrid_delta "
          "positive_weeks weeks", estimates)
    write(out, "Figure_4ab", "series arm share full_H hybrid_H full_pointwise_lo full_pointwise_hi "
          "GS GP observed_min observed_max", curves)
    write(out, "Figure_4c", "series share_low share_high delta lower upper coverage", contrasts)
    write(out, "Table_S25", "series share_low share_high delta pointwise_lo pointwise_hi "
          "conditional_item_lo conditional_item_hi top_five_variance_pct", weekly)
    write(out, "Table_S26", "series definition share_low share_high delta hybrid_delta "
          "difference pointwise_lo pointwise_hi", hybrid)
    write(out, "S16_pointwise", "series definition share_low share_high block_weeks delta "
          "pointwise_lo pointwise_hi", sensitivity)
    expected = [[4.806, .410, 4.395, 4.341, 20, 20], [3.379, 2.593, .786, .703, 20, 20],
                [.876, 2.231, -1.355, .700, 1, 11], [1.276, 1.172, .103, .192, 6, 11]]
    equal(np.round([r[3:] for r in estimates], 3), expected, "Table 2 printed values")
    equal(np.round([r[4:6] for r in contrasts], 3),
          [[3.141, 5.668], [.595, .982], [-1.941, -.779], [-.027, .223]],
          "Figure 4c printed intervals")
    print("Table 2 and Figure 4: 34 curve points and four contrasts checked.")


def tier_examples(root, out):
    """S14. Recompute S21 independently in double precision. See tier.py for exact arithmetic."""
    def value(k, prob, mass):
        v = np.zeros(k + 1)
        for _ in range(10 * k):
            v[1:] += np.maximum(prob[:, None] - np.diff(v), 0).T @ mass
        return v[-1] * 1000 / k

    cases = []
    for r in read_csv(root, "tier.csv"):
        p, d = float(r["share"]), float(r["half_range"])
        steps = []
        for k in (1, 20):
            original = value(k, np.array([.005, .05, .15]), np.array([.6 - p, .4, p]))
            refined = value(k, np.array([.005, .02, .08, .15 - d, .15 + d]),
                            np.array([.6 - p, .2, .2, p/2, p/2]))
            steps.append(refined - original)
        probs = np.array([math.comb(200, j)*p**j*(1-p)**(200-j) for j in range(201)])
        shortage = probs @ np.maximum(20 - np.arange(201), 0)
        exchanges = probs @ np.clip(np.arange(201) - 20, 0, 20)
        row = [shortage, exchanges, *steps, steps[1] - steps[0]]
        equal(row, [float(r[key]) for key in ("shortfall", "exchanges", "short", "pooled", "H")],
              "S21 dynamic program")
        cases.append([d, p, *row])
    write(out, "Table_S21", "half_range share shortfall_per_cycle replacements_per_cycle GS GP H",
          cases)


def timing(root, out):
    """S18-S19 use a different calendar and seed from the D/F analysis."""
    all_weeks = read_csv(root, "quota.zip/review/all_weeks.csv")
    week = index(all_weeks, "series", "week", "rate")
    main = [r for r in all_weeks if r["rate"] == "10"]
    scatter = [r for r in main if r["series"] in "ECRM"]
    check(len(scatter) == 53 and int((col(scatter, "fullH") > 0).sum()) == 50, "S1 source weeks")
    equal(col(scatter, "fullGP") - col(scatter, "fullGS"), col(scatter, "fullH"), "S1 full H")
    write(out, "Figure_S1", "series week eligible_visits full_H",
          [[r["series"], r["week"], r["N"], float(r["fullH"])] for r in scatter])
    check(col(scatter, "N").sum() == 4303096, "S1 full-week sample size")
    decomposition = []
    for name, groups in (("AB", "AB"), ("four_sources", "ECRM"), ("Y", "Y")):
        for term, first, last in (("carryover", "S", "C"), ("early_release", "C", "P")):
            marginal = []
            for g in groups:
                sub = [r for r in main if r["series"] == g]
                marginal.append([(col(sub, s + last) - col(sub, s + first)).mean() for s in "OA"])
            o, a = np.mean(marginal, axis=0)
            decomposition.append([name, term, o, a, a-o])
    write(out, "Table_S27", "series change gain_O gain_A delta_G", decomposition)
    # This replay.csv contains horizon-specific outcomes. The monthly deletion
    # check under quota.zip/inputs/replay.csv is an unrelated input.
    replay = read_csv(root, "horizon/replay.csv")
    check(len(index(replay, "cohort", "week", "rate", "L")) == 1200, "S19 horizon panels")
    reference = index(read_csv(root, "horizon/sensitivity.csv"), "rate", "L")
    for schedule in "SCP":
        equal(col(replay, "A"+schedule) - col(replay, "O"+schedule),
              col(replay, "G"+schedule), "S19 gain " + schedule)
    equal(col(replay, "GP") - col(replay, "GS"), col(replay, "H"), "S19 H")
    equal(col(replay, "GP") - col(replay, "GC"), col(replay, "early"), "S19 early release")
    equal(col(replay, "early") + col(replay, "carry"), col(replay, "H"), "S19 decomposition")
    fields = "OS OC OP AS AC AP GS GC GP H carry early".split()
    records = []
    for rate in ("5", "10", "20"):
        for horizon in range(20, 201, 20):
            rows = [dict(r, group=r["cohort"]) for r in replay
                    if r["rate"] == rate and int(r["L"]) == horizon]
            check(len(rows) == 40 and col(rows, "n").sum() == 1922538, "S19 common interior")
            if horizon == 200:
                source = [week[r["group"], r["week"], rate] for r in rows]
                for name in fields:
                    equal(col(rows, name), col(source, name), "S19 horizon 200 vs quota " + name)
            y = pair(rows, "AB", fields)
            limits = ci(resample(y, timing=True))
            ref = reference[rate, str(horizon)]
            result = [rate, horizon]
            for j, metric in enumerate(fields):
                triple = [y[:, j].mean(), *limits[:, j]]
                equal(triple, [float(ref[metric + suffix]) for suffix in ("", "_lo", "_hi")],
                      "S19 " + metric)
                if metric in ("H", "early"):
                    result.extend(triple)
            records.append(result)
    header = "quota_pct visits H H_pointwise_lo H_pointwise_hi early early_pointwise_lo early_pointwise_hi"
    write(out, "Figure_S2", header, records)
    write(out, "Table_S28", header, [r for r in records if r[1] in (20, 100, 200)])
    print("S27-S28 and figures S1-S2: 53 source-weeks and 30 horizon/quota combinations checked.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Directory containing weekly_audit.csv")
    parser.add_argument("--out", type=Path, required=True, help="Separate output directory")
    args = parser.parse_args()
    root, out = args.input.resolve(), args.out.resolve()
    check(root.is_dir(), "source directory exists")
    check(out != root and root not in out.parents, "write results outside the source tree")
    out.mkdir(parents=True, exist_ok=True)
    new = read_csv(root, "composition.zip/results/new.csv")
    earlier = read_csv(root, "composition.zip/results/earlier.csv")
    stats = groups_and_sensitivity(root, out, new, earlier)
    state_check(root, out)
    tier_examples(root, out)
    table2_and_figure4(root, out, stats)
    timing(root, out)
    print("Aggregate-data checks passed. The script did not reconstruct private event-level inputs.")


if __name__ == "__main__":
    main()


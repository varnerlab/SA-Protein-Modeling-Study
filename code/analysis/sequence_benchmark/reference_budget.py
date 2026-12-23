"""Estimate serial prediction time from archived, anonymous counts and local timings only."""

import argparse
import hashlib
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.optimize import nnls

from reference_release import DECISION
from reference_sources import OUT, check, digest, read, save, table
from score import METHODS, N

TIMES = OUT.parent / "evidence-audit/controls"
SCENARIOS = {"one_per_chain": (0,), "two_per_chain": (0, 3)}


def calibrate():
    records = []
    for name, expected in [
        ("backend_pairs", "d3b9727cf8e1448ccd574d93a8087347e617d9ed691ac7b1af07b5a92337f548"),
        ("backend_prefetch", "7084f163766a5c2b1a2601492045ec660e10cf12c960d84c3b45f3c65ba53a82"),
        ("pilot_scores", "29a92cb5c0c4176832eff59bb6b863b12ed27bb900454e21056b4d2416b1a6a7"),
    ]:
        path = TIMES / (name + ".csv")
        check(digest(path) == expected, path)
        for r in read(path):
            records.append((int(r["length"]), float(r["seconds"])))
    x, y = np.array(records).T
    check(len(records) == 119 and (x.min(), x.max()) == (23, 271), "timing cohort")
    check(not np.any((x > 91) & (x < 240)), "timing gap")
    grid = np.arange(1, 1001)
    knots = np.unique(x)
    seconds = np.array([np.median(y[x == k]) for k in knots])
    straight = np.interp(grid, knots, seconds)
    for edge, mask in [(0, grid < knots.min()), (-1, grid > knots.max())]:
        straight[mask] = seconds[edge] * (grid[mask] / knots[edge]) ** 2
    curves = {"linear_bridge": straight}
    fits = []
    for power in (2, 3):
        def basis(length):
            t = length / 100
            return np.column_stack((np.ones_like(t), t, t**power))
        coeff, _ = nnls(basis(x), y)
        curve = basis(grid) @ coeff
        curves["power_" + str(power)] = curve
        fits.append(dict(power=power, n=len(x), intercept=coeff[0], per_100=coeff[1], power_term=coeff[2],
                         median_absolute_error=np.median(abs(basis(x) @ coeff - y))))
    return curves, fits


def size_counts(raw, info, draws):
    h, n = int(info["held"]), int(info["n"])
    check(METHODS[:2] == ("SA", "consensus_noise") and N == 150, "layout")
    pairs = np.frombuffer(raw, dtype="<u2").reshape(-1, 2)
    common, stride = h * (n + h), N * (N + n + h)
    check(len(pairs) == common + stride * len(METHODS), "counts size")
    for block, ids in enumerate((np.array([5 * chain + j for chain in range(30) for j in draws]),
                                  np.arange(30 * len(draws)))):
        start = common + block * stride
        equals, overlap = pairs[start:start + N*N].T.reshape(2, N, N)
        lengths = np.diag(overlap).astype(int)
        check(np.all(lengths == np.diag(equals)) and np.all(lengths > 0), "self comparison")
        # Equal length and complete agreement identify equivalent archived rows within a single arm and fit.
        same = (equals == lengths[:, None]) & (equals == lengths[None, :])
        repeated = np.tril(same[np.ix_(ids, ids)], -1).any(axis=1)
        yield lengths[ids].tolist(), lengths[ids[~repeated]].tolist()


def work(panel):
    folds = defaultdict(list)
    for r in read(OUT / "intact/data/ledger.csv"):
        if r["pfam"] in panel and r["eligible"] == "1":
            folds[r["pfam"], r["fold"]].append(r)
    fits = {(r["pfam"], r["fold"]): r for r in read(OUT / "fits.csv")}
    jobs = {}
    for archive in sorted((OUT / "reference-2026-12-22").glob("filtered-*.zip")):
        with ZipFile(archive) as z:
            for member in z.namelist():
                if not member.endswith(".counts"):
                    continue
                pf, fold = Path(member).stem.split("-")
                if pf not in panel:
                    continue
                info = fits[pf, fold]
                raw = z.read(member)
                check(hashlib.sha256(raw).hexdigest() == info["counts_sha256"], member)
                natural = folds[pf, fold]
                check(natural and (pf, fold) not in jobs, member)
                # Exclude direct reference-source comparisons even in the secondary panels.
                controls = [r for r in natural if r["source"] != panel[pf]["accession"]]
                check(controls, (pf, fold, "no control"))
                tally = defaultdict(dict)
                for scenario, draws in SCENARIOS.items():
                    for method, lengths in zip(("SA", "consensus"), size_counts(raw, info, draws), strict=True):
                        tally[scenario][method] = lengths
                    tally[scenario]["natural"] = ([int(r["length"]) for r in controls],
                                                  list({r["sha256"]: int(r["length"]) for r in controls}.values()))
                jobs[pf, fold] = tally
    check(len(jobs) == 5 * len(panel) and set(jobs) == set(folds), "split coverage")
    return jobs


def estimate(panel):
    jobs = work(panel)
    curves, fits = calibrate()
    groups = defaultdict(list)
    details = []
    for (pf, fold), tasks in sorted(jobs.items()):
        item = panel[pf]
        for scenario, methods in tasks.items():
            all_lengths = [k for gross, _ in methods.values() for k in gross]
            unique = [k for _, reduced in methods.values() for k in reduced]
            check(min(unique) > 0 and max(unique) <= 1000, "length")
            row = dict(pfam=pf, fold=fold, group=item["group"], scenario=scenario,
                       sa=len(methods["SA"][0]), consensus=len(methods["consensus"][0]),
                       natural=len(methods["natural"][0]), gross=len(all_lengths), distinct=len(unique),
                       timing_gap=sum(91 < k < 240 for k in unique), outside=sum(k < 23 or k > 271 for k in unique),
                       shortest=min(unique), longest=max(unique))
            for name, weights in curves.items():
                row[name + "_hours"] = sum(weights[k-1] for k in unique) / 3600
            row["gross_hours"] = sum(curves["power_3"][k-1] for k in all_lengths) / 3600
            details.append(row)
            groups["with_sensitivity", scenario].append(row)
            if item["group"] == "main":
                groups["main", scenario].append(row)
            if item["pilot"] == "1" and fold == "1" and scenario == "one_per_chain":
                groups["pilot_with_references", scenario].append(row)
    totals = []
    for (subset, scenario), rows in sorted(groups.items()):
        summary = dict(subset=subset, scenario=scenario, families=len({r["pfam"] for r in rows}), splits=len(rows),
                       min_length=min(r["shortest"] for r in rows), max_length=max(r["longest"] for r in rows))
        for key in ("sa", "consensus", "natural", "gross", "distinct", "timing_gap", "outside",
                    "linear_bridge_hours", "power_2_hours", "power_3_hours", "gross_hours"):
            summary[key] = sum(r[key] for r in rows)
        summary["bridge_days"] = summary["linear_bridge_hours"] / 24
        summary["cubic_days"] = summary["power_3_hours"] / 24
        totals.append(summary)
    check(sum(r["pilot"] == "1" for r in panel.values()) == 4, "pilot roster")
    return fits, details, totals


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    panel = {r["pfam"]: r for r in read(DECISION / "decisions.csv") if r["group"] in ("main", "sensitivity")}
    for name, rows in zip(("calibration", "workload", "budget"), estimate(panel), strict=True):
        for row in rows:
            for key, value in row.items():
                if isinstance(value, (float, np.floating)):
                    row[key] = round(float(value), 8)
        save(DECISION / (name + ".csv"), table(rows), args.create)
        print(name, len(rows), "verified")

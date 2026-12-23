"""Independently verify the matching objective and selected statistics from the fixed count archives."""

from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, median
import sys

import numpy as np
from numba import njit

from census import ROOT, check, digest, read
from followup_gaps import REPORT, reference, verified
from intact import BASE, DATA
from intact_score import N
from followup_scores import CONTROLS


@njit
def optimum(x, y, tolerance):
    # Sorted one-dimensional matches can be uncrossed without increasing absolute distance.
    a = np.sort(x)
    b = np.sort(y)
    size = np.zeros((len(a)+1, len(b)+1), np.int32)
    cost = np.zeros(size.shape)
    for i in range(1, len(a)+1):
        for j in range(1, len(b)+1):
            n, c = size[i-1, j], cost[i-1, j]
            if size[i, j-1] > n or (size[i, j-1] == n and cost[i, j-1] < c):
                n, c = size[i, j-1], cost[i, j-1]
            delta = abs(a[i-1]-b[j-1])
            if delta <= tolerance+1.e-10:
                more, total = size[i-1, j-1]+1, cost[i-1, j-1]+delta
                if more > n or (more == n and total < c):
                    n, c = more, total
            size[i, j], cost[i, j] = n, c
    return size[-1, -1], cost[-1, -1]


def independent(folder):
    matches, groups = defaultdict(list), defaultdict(list)
    for r in read(REPORT/"matches.csv"):
        matches[r["pfam"], r["fold"]].append(r)
    for r in read(DATA/"ledger.csv"):
        if r["fold"] and int(r["eligible"]):
            groups[r["pfam"], r["fold"]].append(r["component"])
    totals = defaultdict(Counter)
    for r in reference():
        train, test, _, models = verified(folder, r)
        key = r["pfam"], r["fold"]
        lengths = np.count_nonzero(train, axis=1)
        sizes = np.count_nonzero(test, axis=1)
        nn = {}
        for method, (within, tr, te, _) in models.items():
            width = np.diag(within[0]).astype(int)
            nn[method] = 100*np.max(tr[0]/(width[:, None]+(lengths-tr[1])), 1)
            # Cross-multiply the group threshold, avoiding floating-point comparison at 50%.
            hits = (2*te[0] >= width[:, None]+(sizes-te[1])).any(axis=0)
            hits_by_group = {g for g, hit in zip(groups[key], hits, strict=True) if hit}
            totals[key[0], method].update(groups=len(set(groups[key])), covered=len(hits_by_group))
        logs = matches.pop(key)
        check(len(logs) == 6 and set(t["control"] for t in logs) == set(CONTROLS), key)
        for t in logs:
            x, y = nn["SA"], nn[t["control"]]
            n, cost = optimum(x, y, int(t["limit"]))
            ids = [np.array(v.split(), dtype=int)-1 for v in [t["sa"], t["comparator"]]]
            check(all(len(u) == len(set(u)) == n and np.all((u >= 0) & (u < N)) for u in ids), key)
            diff = np.abs(x[ids[0]]-y[ids[1]])
            check(np.all(diff <= int(t["limit"])+1.e-10) and abs(diff.sum()-cost) < 1.e-7
                  and int(t["pairs"]) == n and bool(int(t["admitted"])) == (n >= 75), key)
        # Direct resampling allows an independent cell-by-cell check of both frequency scores.
        counts = models["resample"][1]
        exact = (counts[0] == lengths) & (counts[0] == np.diag(models["resample"][0][0])[:, None])
        check(exact.any(axis=1).all(), key)
        draw = train[exact.argmax(axis=1)]
        valid = test.any(0) & draw.any(0)
        squared = np.sum(((test > 0).mean(0)-(draw > 0).mean(0))**2)
        tv = 0.
        for j in np.flatnonzero(valid):
            p, q = [np.bincount(a[:, j], minlength=21)[1:] for a in (test, draw)]
            tv += np.abs(p/p.sum()-q/q.sum()).sum()/2
        totals[key[0], "resample"].update(tv=tv, n=int(valid.sum()), sq=squared, w=test.shape[1])
    check(not matches and len(totals) == 1350, "incomplete matching checks")
    for row in read(REPORT/"secondary.csv"):
        a = totals[row["pfam"], row["method"]]
        check(a["covered"] == int(row["covered"]) and a["groups"] == int(row["groups"]), row["pfam"])
        if row["method"] == "resample":
            check(abs(100*a["tv"]/a["n"]-float(row["tv"])) < 1.e-9 and
                  abs(100*np.sqrt(a["sq"]/a["w"])-float(row["occupancy_rmse"])) < 1.e-9, row["pfam"])
    print("Verified matching count and minimum cost for 4,050 cases, group coverage for 1,350 rows,",
          "and both frequency statistics for all 135 resampling controls.")


def verify_contrasts():
    # Rebuild the association contrasts with explicit family, fold and replicate keys.
    runs = read(REPORT/"association_runs.csv")
    scores = {(r["pfam"], int(r["fold"]), int(r["rep"])): r for r in runs}
    check(len(scores) == len(runs) == 6750, "replicates")
    profiles = {(r["pfam"], int(r["fold"])): r for r in read(REPORT/"profile_folds.csv")}
    natural = {r["pfam"]: r for r in read(BASE/"reference_family.csv")}
    results = read(REPORT/"association_family.csv")
    check(len(natural) == len(results) == 135 and len(profiles) == 675, "association coverage")
    for r in results:
        pf = r["pfam"]
        for metric in ("raw", "apc"):
            averages = [mean(float(scores[pf, j, rep][metric]) for j in range(1, 6)) for rep in range(10)]
            hmm = mean(float(profiles[pf, j][metric]) for j in range(1, 6))
            values = dict(SA=averages[0], profile=hmm, natural=float(natural[pf][metric]),
                          SA_minus_null=averages[0]-median(averages[1:]), SA_minus_profile=averages[0]-hmm)
            for k, value in values.items():
                check(abs(float(r[metric+"_"+k])-value) < 1.e-10, (pf, metric, k))
    # Verify totals and the paired timing ratios, including the selected width ranks.
    from followup_time import panel
    times = read(REPORT/"times.csv")
    timing = read(REPORT/"speed.csv")
    check(len(times) == 36 and len(timing) == 6, "timing panel")
    for row, (_, case) in zip(timing, panel(), strict=True):
        check(all(row[k] == case[k] for k in ("pfam", "n", "width", "fold")), "timing case")
        totals = []
        for model in ("SA", "potts"):
            runs = [r for r in times if r["pfam"] == row["pfam"] and r["method"] == model]
            check(sorted(r["rep"] for r in runs) == ["1", "2", "3"], row["pfam"])
            for r in runs:
                check(abs(float(r["fit_s"])+float(r["draw_s"])-float(r["total_s"])) < 1.e-8, r)
            totals.append(median(float(r["total_s"]) for r in runs))
            check(totals[-1] == float(row[model+"_total_s"]), model)
        check(abs(totals[1]/totals[0]-float(row["potts_over_SA"])) < 1.e-9, row["pfam"])
    print("All 135 association contrasts and six serial timing comparisons verified.")


def check_saved():
    records = read(REPORT/"checksums.csv")
    check(len(records) == len({r["file"] for r in records}) and len(records) > 30, "follow-up file list")
    for row in records:
        check(digest(ROOT/row["file"]) == row["sha256"], row["file"])
    verify_contrasts()
    print("Follow-up checksums verified.")


if __name__ == "__main__":
    if len(sys.argv) == 2:
        independent(Path(sys.argv[1]))
    if len(sys.argv) == 1 or (REPORT/"checksums.csv").exists():
        check_saved()

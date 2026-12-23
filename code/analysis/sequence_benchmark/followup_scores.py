"""Compute the secondary endpoints from the saved comparison counts, without refitting."""

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np

from additional import pair_counts
from census import OUT, check, digest, read
from followup_gaps import REPORT, reference, verified
from intact import BASE, DATA, table, save
from intact_score import ALL, identity
from score import METHODS, N, matched, pair_values, pct
from summarize import resamples

CONTROLS = ("consensus_noise", "tree", "profile", "add_one", "potts")
PLAN = "bd0673c226f331e5085615cbf9be6bbf119494e1a80bc5e815a3bf064781e923"


def groups(rows, length=False):
    primary = [r for r in rows if r["panel"] == "primary"]
    yield "primary", primary
    for d in ("20-50", "51-100"):
        yield d, [r for r in primary if r["depth_band"] == d]
    if length:
        for band in ("short", "medium", "long"):
            yield band, [r for r in primary if r["length_band"] == band]
    yield "supplement", [r for r in rows if r["panel"] == "supplement"]


def summarize(key, rows, fields, length=False):
    result = []
    for label, data in groups(rows, length):
        usable = [r for r in data if r.get("eligible", 1)]
        indices = resamples(usable) if label == "primary" and len(usable) >= 10 else None
        for field in fields:
            values = np.array([r[field] for r in usable], float)
            check(np.isfinite(values).all(), (key, field))
            low = high = ""
            if indices is not None:
                low, high = np.percentile(np.median(values[indices], axis=1), [2.5, 97.5])
            result.append(dict(comparison=key, group=label, field=field, available=len(data), families=len(usable),
                               median=np.median(values) if usable else "", low=low, high=high,
                               positive=int((values > 1.e-10).sum()), negative=int((values < -1.e-10).sum()),
                               tied=int((abs(values) <= 1.e-10).sum())))
    return result


@lru_cache(None)
def expected():
    return {(r["pfam"], r["method"]): r for r in read(BASE/"family.csv") if r["view"] == "intact_union"}


@lru_cache(None)
def components():
    records = defaultdict(list)
    for r in read(DATA/"ledger.csv"):
        if r["fold"] and int(r["eligible"]):
            records[r["pfam"], int(r["fold"])].append((int(r["index"]), r["component"]))
    return records


def fold_stats(own, training, testing, group, idx):
    subset = testing[idx]
    within = pair_values(own[np.ix_(idx, idx)])
    best = subset.max(axis=0)
    hits = sum(int(np.any(best[group == g] >= 50.)) for g in np.unique(group))
    return dict(pairs=within, forward=subset.max(axis=1), reverse=best, training=training[idx].max(axis=1),
                groups=len(np.unique(group)), hit=hits)


def aggregate(records, target):
    within = np.concatenate([r["pairs"] for r in records])
    values = dict(error=np.mean(np.abs(pct(within)-target)),
                  coverage=100.*sum(r["hit"] for r in records)/sum(r["groups"] for r in records))
    for k in ("forward", "reverse", "training"):
        values[k] = np.mean(np.concatenate([r[k] for r in records]))
    return values


def occupancy_error(within, observed, cross):
    # Within each set, mean overlap equals the sum of squared occupancy frequencies including self-pairs.
    result = within[1].mean()+observed[1].mean()-2*cross[1].mean()
    check(result >= -1.e-9, "negative squared occupancy error")
    return max(0., result)


def aligned_frequency(folder, pf, j):
    data = {r["method"]: (float(r["tv"]), int(r["positions"]))
            for r in read(folder/"fits"/f"{pf}-{j}.scores")}
    for method in ALL[len(METHODS):]:
        branch = "potts" if method == "potts" else "additional"
        with np.load(folder/branch/f"{pf}-{j}-{method}.npz") as z:
            data[method] = float(z["tv"]), int(z["sites"])
    check(set(data) == set(ALL), pf)
    return data


def count_possible(x, y, limit):
    # Sorted pairs give an independent maximum cardinality check for the interval constraint.
    a, b = sorted(x), sorted(y)
    i = j = total = 0
    while i < len(a) and j < len(b):
        if abs(a[i]-b[j]) <= limit+1.e-10:
            total += 1
            i += 1
            j += 1
        elif a[i] < b[j]:
            i += 1
        else:
            j += 1
    return total


def fold(folder, row):
    pf, j = row["pfam"], int(row["fold"])
    train, test, _, models = verified(folder, row)
    sizes, held = np.count_nonzero(train, 1), np.count_nonzero(test, 1)
    components_here = sorted(components()[pf, j])
    group = np.array([g for _, g in components_here])
    check(len(group) == len(test), pf)
    reference_counts = pair_counts(test, test)
    target = pair_values(identity(reference_counts, held, held, False))
    freq = aligned_frequency(folder, pf, j)
    with np.load(folder/"potts"/f"{pf}-{j}-potts.npz") as z:
        ix, unchanged = z["starts"], int(z["unchanged"])
    check(len(ix) == N and ix.min() >= 0 and ix.max() < len(train), pf)
    origin = train[ix]
    models["initial"] = (pair_counts(origin, origin), pair_counts(origin, train), pair_counts(origin, test), 0)
    scores, logs, selected, data = {}, [], {}, {}
    for method, (within, training, testing, _) in models.items():
        length = np.diag(within[1]).astype(int)
        a = identity(within, length, length, False)
        b = identity(training, length, sizes, False)
        c = identity(testing, length, held, False)
        scores[method] = fold_stats(a, b, c, group, np.arange(N))
        scores[method]["exact"] = int((b.max(1) == 100).sum())
        if method != "initial":
            tv, sites = freq[method]
            check(0 <= tv <= 1 and 0 < sites <= np.count_nonzero(test.any(0)), (pf, j, method))
            scores[method].update(tv=tv, sites=sites, width=train.shape[1],
                                  squared=occupancy_error(within, reference_counts, testing))
        if method == "potts":
            start = b[np.arange(N), ix]
            check(int((start == 100).sum()) == unchanged, (pf, j, "Potts starts"))
        if method in (*CONTROLS, "SA"):
            data[method] = a, b, c
    check(scores["initial"]["exact"] == scores["resample"]["exact"] == N, (pf, j))
    for control in CONTROLS:
        for limit in ([2, 1] if control == "consensus_noise" else [2]):
            left, right = data["SA"], data[control]
            u, v, gaps = matched(left[1], right[1], limit)
            check(len(u) == len(set(u)) == len(set(v)) == count_possible(left[1].max(1), right[1].max(1), limit)
                  and np.all(gaps <= limit+1.e-10), (pf, j, control, limit))
            logs.append(dict(pfam=pf, panel=row["panel"], fold=j, control=control, limit=limit, pairs=len(u),
                             admitted=int(len(u) >= 75), mean_gap=gaps.mean() if len(u) else "",
                             max_gap=gaps.max() if len(u) else "", sa=" ".join(map(str, u+1)),
                             comparator=" ".join(map(str, v+1))))
            if len(u) >= 75:
                selected[control, limit] = (fold_stats(*left, group, u), fold_stats(*right, group, v))
    return target, scores, logs, selected, unchanged, len(held), np.count_nonzero(test.any(0))


def family(args):
    folder, meta, folds = args
    info = {key: meta[key] for key in ("pfam", "panel", "depth_band", "length_band")}
    pf = meta["pfam"]
    cells = [fold(folder, r) for r in folds]
    target = pct(np.concatenate([r[0] for r in cells]))
    summaries, full = [], {}
    for method in (*ALL, "initial"):
        records = [r[1][method] for r in cells]
        values = aggregate(records, target)
        full[method] = values
        if method == "initial":
            continue
        old = expected()[pf, method]
        for key in ("error", "forward", "reverse", "training"):
            check(abs(values[key]-float(old[key])) < 1.e-9, (pf, method, key))
        sites = sum(r["sites"] for r in records)
        total = sum(r["width"] for r in records)
        summaries.append(dict(**info, method=method, **values, exact=sum(r["exact"] for r in records),
                              groups=sum(r["groups"] for r in records), covered=sum(r["hit"] for r in records),
                              tv=100.*sum(r["tv"]*r["sites"] for r in records)/sites, sites=sites,
                              test_sites=sum(r[6] for r in cells), alignment_sites=total,
                              occupancy_rmse=100.*np.sqrt(sum(r["squared"] for r in records)/total)))
    starts = dict(**info, draws=N*5, unchanged=sum(r[4] for r in cells), held=sum(r[5] for r in cells))
    for key in ("error", "forward", "reverse", "coverage"):
        starts[key+"_initial"] = full["initial"][key]
        starts[key+"_final"] = full["potts"][key]
        starts[key+"_delta"] = full["potts"][key]-full["initial"][key]
    comparisons = []
    for control in CONTROLS:
        for limit in ([2, 1] if control == "consensus_noise" else [2]):
            usable = [(r[0], r[3][control, limit]) for r in cells if (control, limit) in r[3]]
            total = sum(len(t) for t, _ in usable)
            eligible = len(usable) >= 3 and total >= 10
            result = dict(**info, control=control, limit=limit, eligible=int(eligible), folds=len(usable),
                          test_pairs=total, pairs=sum(len(p[0]["training"]) for _, p in usable))
            if eligible:
                matched_ref = pct(np.concatenate([t for t, _ in usable]))
                sides = [aggregate([p[k] for _, p in usable], matched_ref) for k in (0, 1)]
            for key in ("error", "forward", "reverse", "training", "coverage"):
                result[key] = sides[0][key]-sides[1][key] if eligible else ""
            comparisons.append(result)
    return summaries, starts, comparisons, [item for cell in cells for item in cell[2]]


def main(folder):
    check(digest(REPORT/"plan.md") == PLAN, "analysis plan")
    by_pf = defaultdict(list)
    for r in reference():
        by_pf[r["pfam"]].append(r)
    cohort = sorted(read(OUT/"cohort.csv"), key=lambda x:x["pfam"])
    tasks = [(folder, m, by_pf[m["pfam"]]) for m in cohort]
    summaries, starts, pairs, logs = [], [], [], []
    with ProcessPoolExecutor(6) as pool:
        for s, a, b, c in pool.map(family, tasks):
            summaries.extend(s)
            starts.append(a)
            pairs.extend(b)
            logs.extend(c)
    check(len(summaries) == 1350 and len(logs) == 4050, "secondary coverage")
    totals = summarize("potts_final_minus_start", starts,
                       ["error_delta", "forward_delta", "reverse_delta", "coverage_delta"], True)
    for method in ALL:
        rows = [r for r in summaries if r["method"] == method]
        totals.extend(summarize(method, rows, ["coverage", "tv", "occupancy_rmse"]))
        if method != "SA":
            deltas = [dict(r, **{k: left[k]-r[k] for k in ("coverage", "tv", "occupancy_rmse")})
                      for left, r in zip(summaries[::len(ALL)], rows, strict=True)]
            totals.extend(summarize("SA_minus_"+method, deltas, ["coverage", "tv", "occupancy_rmse"]))
    for control, limit in dict.fromkeys((r["control"], r["limit"]) for r in pairs):
        rows = [r for r in pairs if r["control"] == control and r["limit"] == limit]
        totals.extend(summarize(f"matched_{control}_{limit}", rows,
                                ["error", "forward", "reverse", "training", "coverage"]))
    for name, rows in [("secondary", summaries), ("matches", logs), ("matched", pairs),
                       ("starts", starts), ("summary", totals)]:
        save(REPORT/(name+".csv"), table(rows), True)
    print(len(summaries), "family-method comparisons and", len(logs), "matching decisions verified.")


if __name__ == "__main__":
    main(Path(sys.argv[1]))

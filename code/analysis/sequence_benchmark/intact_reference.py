"""Measure agreement in natural column associations between disjoint training and test groups."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from numba import njit

from census import OUT, check, read
from intact import BASE, save, table, verify
from intact_run import arrays, locked
from summarize import resamples

REPS = 99


@njit(nogil=True)
def information(rows):
    # The historical estimator adds 1/20 per joint cell and one per marginal cell.
    n, width = rows.shape
    terms = np.arange(n+1) + .05
    margin = np.arange(n+1) + 1.
    f = terms*np.log(terms)
    g = margin*np.log(margin)
    joint_step = f[1:] - f[:-1]
    single_step = g[1:] - g[:-1]
    base = 400*f[0] - 40*g[0]
    joint = np.zeros((21, 21), np.int64)
    left = np.zeros(21, np.int64)
    right = np.zeros(21, np.int64)
    values = np.empty(width*(width-1)//2)
    means = np.zeros(width)
    k = 0
    for i in range(width):
        for j in range(i+1, width):
            # Update only observed cells. The same rows enter both marginals.
            total, term = 20, base
            for row in range(n):
                a, b = rows[row, i], rows[row, j]
                if a and b:
                    term += joint_step[joint[a, b]] - single_step[left[a]] - single_step[right[b]]
                    joint[a, b] += 1
                    left[a] += 1
                    right[b] += 1
                    total += 1
            for row in range(n):
                a, b = rows[row, i], rows[row, j]
                joint[a, b] = left[a] = right[b] = 0
            values[k] = max(0., term/total + np.log(total))
            means[i] += values[k]
            means[j] += values[k]
            k += 1
    # Subtract the product of the off-diagonal means divided by the grand mean.
    means /= width-1
    grand = values.mean()
    adjusted = values.copy()
    k = 0
    for i in range(width):
        for j in range(i+1, width):
            adjusted[k] -= means[i]*means[j]/grand
            k += 1
    return values, adjusted


def normalize(x):
    z = np.array(information(x))
    z -= z.mean(axis=1, keepdims=True)
    length = np.linalg.norm(z, axis=1, keepdims=True)
    check(np.all(length > 1.e-11), "constant association scores")
    return z/length


def permute(x, rng):
    # Sorting independent random ranks among nonzero entries preserves the exact gap mask.
    present = x != 0
    order = np.argsort(np.where(present, rng.random(x.shape), 2.), axis=0)
    target = np.zeros_like(x)
    ranks = np.cumsum(present, axis=0)-1
    a, b = np.nonzero(present)
    target[a, b] = x[order[ranks[a, b], b], b]
    return target


def benchmark(args):
    folder, pf = args
    folds, effects = [], []
    for j in range(1, 6):
        x, y, _ = arrays(folder, pf, j)
        # This reference diagnostic selects columns observed in at least 80% of each side.
        mask = (5*np.count_nonzero(x, 0) >= 4*len(x)) & (5*np.count_nonzero(y, 0) >= 4*len(y))
        train, test = (np.asfortranarray(z[:, mask]) for z in (x, y))
        check(mask.sum() >= 3, (pf, j))
        a = normalize(train)
        rng = np.random.default_rng([20261222, int(pf[2:]), j])
        scores = np.empty((REPS+1, 2))
        for b in range(REPS+1):
            ref = test if b == 0 else permute(test, rng)
            if b == 1:
                check(np.array_equal(np.sort(test, axis=0), np.sort(ref, axis=0))
                      and np.array_equal(test == 0, ref == 0), "permutation")
            scores[b] = np.sum(a*normalize(ref), axis=1)
        effects.append(scores)
        folds.append(dict(pfam=pf, panel=locked()[pf]["panel"], fold=j, train=len(train), test=len(test),
                          sites=int(mask.sum()), raw=scores[0, 0], apc=scores[0, 1],
                          shuffled_raw=np.median(scores[1:, 0]), shuffled_apc=np.median(scores[1:, 1])))
    # Give each fold equal weight, combining the same permutation number across folds.
    stats = np.mean(effects, axis=0)
    family = dict(pfam=pf, panel=locked()[pf]["panel"])
    for i, key in enumerate(("raw", "apc")):
        lo, mid, hi = np.percentile(stats[1:, i], [2.5, 50, 97.5])
        family.update({key: stats[0, i], key+"_lo": lo, key+"_null": mid, key+"_hi": hi,
                       key+"_excess": stats[0, i]-mid})
    return folds, family


def run(folder, workers, create):
    verify(scratch=folder)
    cohort = {r["pfam"]: r for r in read(OUT/"cohort.csv")}
    folds, families, summary = [], [], []
    with ThreadPoolExecutor(workers) as pool:
        for records, row in pool.map(benchmark, [(folder, pf) for pf in locked()]):
            folds.extend(records)
            families.append(row)
    for label in ("primary", "20-50", "51-100", "supplement"):
        rows = [r for r in families if r["panel"] == label or
                (r["panel"] == "primary" and cohort[r["pfam"]]["depth_band"] == label)]
        for key in ("raw", "apc"):
            x = np.array([r[key+"_excess"] for r in rows])
            low = high = ""
            if label != "supplement":
                ix = resamples([cohort[r["pfam"]] for r in rows])
                low, high = np.percentile(np.median(x[ix], axis=1), [2.5, 97.5])
            summary.append(dict(group=label, statistic=key, families=len(rows), median=np.median([r[key] for r in rows]),
                                null=np.median([r[key+"_null"] for r in rows]), excess=np.median(x), low=low, high=high,
                                positive=int((x > 0).sum()), above=sum(int(r[key] > r[key+"_hi"]) for r in rows)))
    for name, rows in [("reference_folds", folds), ("reference_family", families), ("reference_summary", summary)]:
        save(BASE/(name+".csv"), table(rows), create)
    print(len(folds), "natural train/test comparisons and", len(folds)*REPS, "permutations verified.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--workers", type=int, default=8)
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    run(args.folder, args.workers, args.create)

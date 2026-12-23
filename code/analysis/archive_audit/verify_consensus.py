"""Independently verify matching, diversity scores, and the decision for the archived comparison."""

import hashlib
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import lcm

import numpy as np

from match_consensus import REPORT, REPLAY, match
from records import ALPHABET, ROOT, SEEDS, families, fasta, require, table


@lru_cache(None)
def ratio(matches, overlap):
    return Fraction(100 * matches, overlap)


def identity(x, y):
    # Direct comparison of characters avoids the integer matrix coding in the analysis.
    n = matches = 0
    for a, b in zip(x, y, strict=True):
        if a in ALPHABET and b in ALPHABET:
            n += 1
            matches += a == b
    return ratio(matches, n) if 5*n >= 4*len(x) else None


def exact_optimum(a, b, limit):
    # In one dimension crossed pairs can be uncrossed without increasing total distance.
    # The sorted dynamic program optimizes three criteria in exact integer arithmetic.
    unit = lcm(*(v.denominator for v in a+b))
    left = sorted((int(v*unit), i) for i, v in enumerate(a))
    right = sorted((int(v*unit), j) for j, v in enumerate(b))
    previous = [(0, 0, 0)] * (len(b)+1)
    for x, i in left:
        current = [(0, 0, 0)]
        for k, (y, j) in enumerate(right):
            best = min(previous[k+1], current[-1])
            if abs(x-y) <= limit*unit:
                size, gap, order = previous[k]
                best = min(best, (size-1, gap + abs(x-y), order+i+j))
            current.append(best)
        previous = current
    size, gap, order = previous[-1]
    return -size, Fraction(gap, unit), order


def distribution(group):
    pairs = (identity(x, y) for x, y in combinations(group, 2))
    return np.percentile([float(z) for z in pairs if z is not None], np.arange(1, 100))


def verify():
    for row in table(REPORT / "inputs.csv"):
        require(hashlib.sha256((ROOT/row["file"]).read_bytes()).hexdigest() == row["sha256"], row["file"])
    # A greedy closest-pair rule would retain just one pair in this example.
    for offset in (0, 1):
        idx = np.arange(3)
        a = np.array([50., 52., -np.inf])
        b = np.array([52., 54.+offset, -np.inf])
        i, j = match(a, b, idx, idx, 2)
        require(len(i) == 2-offset and set(j) == set(range(2-offset)), "Assignment boundary")
    pairs = table(REPORT / "pairs.csv")
    summary = table(REPORT / "summary.csv")
    estimates = table(REPORT / "uncertainty.csv")
    require(len(summary) == 24 and len(estimates) == 16, "Missing comparisons")
    for rec in families():
        f, k = rec["Family"], rec["PfamID"]
        ref = [s for _, s in fasta(SEEDS/k/"stored_sequences.fasta")]
        sa = [s for _, s in fasta(SEEDS/k/"sa_generation_sequences.fasta")]
        cn = [r["sequence"] for r in table(REPLAY/(k+".csv"))]
        raw = distribution(ref)
        a, b = [[max(identity(s, t) for t in ref) for s in group] for group in (sa, cn)]
        for rec in (r for r in summary if r["family"] == f):
            view = rec["view"]
            if view == "full":
                left = right = list(range(150))
            else:
                limit = int(view.split("_")[1][0])
                matched = [(int(r["sa_row"])-1, int(r["control_row"])-1)
                           for r in pairs if r["family"] == f and r["view"] == view]
                left, right = zip(*matched)
                gaps = [abs(a[i]-b[j]) for i, j in matched]
                require(len(set(left)) == len(set(right)) == len(matched) == int(rec["n"]), (f, view))
                require(max(gaps) <= limit, (f, view, "caliper"))
                result = (len(matched), sum(gaps), sum(left)+sum(right))
                require(result == exact_optimum(a, b, limit), (f, view, "matching objectives"))
            errors = [np.mean(abs(distribution([group[i] for i in indices])-raw))
                      for group, indices in ((sa, left), (cn, right))]
            actual = [float(rec[k]) for k in ("sa_error", "control_error", "advantage")]
            np.testing.assert_allclose(actual, [*errors, errors[1]-errors[0]], atol=1e-10, rtol=0)
    for d in table(REPORT / "decision.csv"):
        rows = [r for r in summary if r["view"] == d["view"] and int(r["n"]) >= 75]
        require(len(rows) == int(d["eligible"]) == 7, "Family count")
        require(all(float(r["advantage"]) < 0 for r in rows), "Direction")
        require(int(d["numerical_criteria_met"]) == 0, "Check pilot decision")
        for r in rows:
            boot, = [e for e in estimates if e["family"] == r["family"] and e["view"] == d["view"]]
            require(int(boot["defined"]) == int(boot["reps"]) == 2000, "Bootstrap coverage")
            require(float(boot["advantage_hi"]) < 0, "Check interval")
    print("Verified input hashes, 16 exact assignments, 24 diversity comparisons and both decisions.")


if __name__ == "__main__":
    verify()

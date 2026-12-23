"""Compare the two fixed runs at matched nearest-neighbor identity, in percentage points."""

import csv
import hashlib
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from compare_sequences import GAP, Q, correlations, matrix, mutual_information, pairwise, pooled_kl
from records import BASELINES, CODE, INPUTS, OUT, ROOT, SEEDS, families, fasta, require, residues, table

REPORT = OUT.parent / "consensus"
REPLAY = REPORT / "replay"
LEVELS = np.arange(1, 100)
LIMITS = (2, 1)
N = 150
MINIMUM = N // 2
REPLICATES = 2000
SEED = 20261222


def write(name, rows):
    dest = REPORT / (name + ".csv")
    with dest.with_suffix(".tmp").open("w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    dest.with_suffix(".tmp").replace(dest)


def inputs():
    # Hash the data, scoring code, settings and written criteria as one inventory.
    for path in [CODE / "Project.toml", CODE / "Manifest.toml", CODE / "baselines/run_consensus_baseline.jl",
                 *(CODE / "src" / f for f in ("Protein.jl", "Utilities.jl", "Reproducibility.jl")),
                 *(Path(__file__).parent / f for f in ("replay_consensus.jl", "match_consensus.py",
                                                       "compare_sequences.py", "records.py")),
                 REPORT / "methods.md", REPORT.parent / "consensus-comparison.md"]:
        path = path.resolve()
        INPUTS[str(path.relative_to(ROOT))] = hashlib.sha256(path.read_bytes()).hexdigest()
    history = {(r["Family"], r["Method"]): r for r in table(BASELINES / "consensus_baseline_results.csv")}
    checks = table(REPLAY / "checks.csv")
    expected = {(f, m, c) for f, m in history for c in ("KL_val", "KL_se", "Nov_val", "Nov_se", "SID_val", "SID_se")}
    require(len(checks) == len(expected) == 96, "Incomplete historical replay")
    for r in checks:
        f, m, c = r["family"], r["method"], r["field"]
        expected.remove((f, m, c))
        require(abs(float(r["replay"]) - float(history[f, m][c])) <= 1e-10, "Historical replay changed")
    novelty = table(REPLAY / "novelty.csv")
    settings = {r["pfam"]: r for r in table(REPLAY / "settings.csv")}
    require(len(novelty) == 1200 and len(settings) == 8, "Incomplete replay")
    return history, novelty, settings


def identity(a, b):
    ids, coverage, _ = pairwise(a, b)
    return np.where(coverage >= .8, 100 * ids, np.nan)


def nearest(ids):
    return np.max(np.where(np.isfinite(ids), ids, -np.inf), axis=1)


@lru_cache(None)
def upper(n):
    return np.triu_indices(n, 1)


def quantiles(values):
    # Use linear interpolation, including for ties and small groups.
    values = np.sort(values[np.isfinite(values)])
    if len(values) == 0:
        return np.full(len(LEVELS), np.nan)
    return np.interp(LEVELS * ((len(values) - 1)/100), np.arange(len(values)), values)


def within(ids, rows):
    i, j = upper(len(rows))
    values = ids[rows[i], rows[j]]
    return quantiles(values), int(np.sum(~np.isfinite(values)))


def match(a, b, left, right, limit):
    """Maximize eligible pairs, minimize total deviation, then prefer earlier archive records."""
    require(len(left) == len(right) <= N, "Expected equal original sample sizes")
    x, y = a[left], b[right]
    with np.errstate(invalid="ignore"):
        gaps = np.abs(x[:, None] - y)
    ok = np.isfinite(gaps) & (gaps <= limit + 1e-10)
    # A forbidden assignment costs more than all possible admissible edges combined.
    # The order penalty moves the total by less than 5e-9 percentage points.
    order = left[:, None] + right
    cost = np.where(ok, np.round(gaps, 11) + order*1e-13, (limit + 1)*N)
    i, j = linear_sum_assignment(cost)
    keep = ok[i, j]
    return left[i[keep]], right[j[keep]]


def frequencies(a):
    counts = np.stack([(a == k).sum(axis=0) for k in range(Q)])
    valid = counts.sum(axis=0)
    return counts / np.maximum(valid, 1), valid > 0


def load(rec, history, novelty, settings):
    k, f, width = rec["PfamID"], rec["Family"], int(rec["L"])
    dim = int(settings[k]["dimension"])
    reference = [s for _, s in fasta(SEEDS / k / "stored_sequences.fasta")]
    sa = fasta(SEEDS / k / "sa_generation_sequences.fasta")
    cn = table(REPLAY / (k + ".csv"))
    scores = [r for r in novelty if r["family"] == f]
    require(len(reference) == int(rec["K"]) and len(sa) == len(cn) == len(scores) == N, f)
    for i, ((name, _), control, r) in enumerate(zip(sa, cn, scores, strict=True)):
        require(i+1 == int(r["index"]) and name == r["sa_id"] and r["control_id"] == control["id"], f)
        v = np.array(control["vector"].split(), dtype=float)
        require(len(v) == dim == int(rec["d_PCA"]) and np.isfinite(v).all(), f)
    samples = ([s for _, s in sa], [r["sequence"] for r in cn])
    raw = matrix(reference)
    arrays = tuple(matrix(s) for s in samples)
    require(raw.shape[1] == width and all(a.shape == (N, width) and not (a == GAP).any() for a in arrays), f)
    nov = tuple(np.array([float(r[key]) for r in scores]) for key in ("sa", "control", "historical_control"))
    for i, label in enumerate(("SA generation", "Consensus+noise")):
        historical = history[f, label]
        require(abs(pooled_kl(reference, samples[i]) - float(historical["KL_val"])) < 1e-10, (f, label, "KL"))
        require(abs(nov[2*i].mean() - float(historical["Nov_val"])) < 1e-10, (f, label, "novelty"))
    return reference, raw, samples, arrays, nov


def compare_family(rec, inputs_, out):
    f, k = rec["Family"], rec["PfamID"]
    reference, raw, samples, arrays, nov = load(rec, *inputs_)
    ref_ids = identity(raw, raw)
    np.fill_diagonal(ref_ids, np.nan)
    ref_nn = nearest(ref_ids)
    eligible = ref_nn[np.isfinite(ref_nn)]
    ref_q, ref_lost = within(ref_ids, np.arange(len(raw)))
    ref_freq, ref_valid = frequencies(raw)
    ref_mi = mutual_information(raw)
    exact = {residues(s) for s in reference}
    cross = [identity(a, raw) for a in arrays]
    nn = [nearest(ids) for ids in cross]
    own = [identity(a, a) for a in arrays]
    all_rows = np.arange(N)
    out["stored"].append(dict(family=f, rows=len(raw), no_neighbor=len(raw)-len(eligible),
                              nn_low=eligible.min(), nn_high=eligible.max(), excluded_pairs=ref_lost,
                              total_pairs=len(raw)*(len(raw)-1)//2))

    # Keep unmatched, primary and tighter analyses in parallel on the original coordinates.
    for limit in (None, *LIMITS):
        view = "full" if limit is None else f"within_{limit}pp"
        selected = (all_rows, all_rows) if limit is None else match(*nn, all_rows, all_rows, limit)
        n = len(selected[0])
        require(n >= 2, (f, view, "too few rows to score"))
        stats = []
        for m, label in enumerate(("SA", "control")):
            rows = selected[m]
            group = arrays[m][rows]
            strings = [samples[m][i] for i in rows]
            best = nn[m][rows]
            valid = best[np.isfinite(best)]
            dist, excluded = within(own[m], rows)
            col, mask = frequencies(group)
            tv = .5 * np.abs(col-ref_freq).sum(axis=0)[ref_valid & mask]
            raw_r, apc = correlations(ref_mi, mutual_information(group))
            s = dict(family=f, view=view, method=label, n=n, no_neighbor=n-len(valid),
                     nn_mean=valid.mean(), nn_min=valid.min(), nn_max=valid.max(),
                     below_stored=sum(valid < eligible.min()), above_stored=sum(valid > eligible.max()),
                     exact=sum(seq in exact for seq in strings), above_90=sum(valid > 90),
                     duplicates=n-len(set(strings)), excluded_pairs=excluded,
                     excluded_cross=int(np.isnan(cross[m][rows]).sum()), total_cross=n*len(raw),
                     pair_error=np.abs(dist-ref_q).mean(), tv_pp=100*tv.mean(), positions=len(tv),
                     raw_r=raw_r, apc_r=apc, kl=pooled_kl(reference, strings),
                     novelty=nov[m][rows].mean(), original_novelty=nov[2*m][rows].mean())
            stats.append(s)
            out["measures"].append(s)
            for level, q, target, nearest_q in zip(LEVELS, dist, ref_q, quantiles(valid), strict=True):
                out["percentiles"].append(dict(family=f, view=view, method=label, percentile=level,
                                               pair_identity=q, stored_pair_identity=target,
                                               nearest_identity=nearest_q))

        a, b = stats
        summary = dict(family=f, view=view, n=n, eligible="" if limit is None else int(n >= MINIMUM),
                       sa_nn=a["nn_mean"], control_nn=b["nn_mean"], signed_gap=a["nn_mean"]-b["nn_mean"],
                       mean_abs_gap="", max_gap="", sa_error=a["pair_error"], control_error=b["pair_error"],
                       advantage=b["pair_error"]-a["pair_error"], tv_advantage=b["tv_pp"]-a["tv_pp"],
                       apc_advantage=a["apc_r"]-b["apc_r"])
        if limit is not None:
            i, j = selected
            gaps = abs(nn[0][i] - nn[1][j])
            require(len(np.unique(i)) == len(np.unique(j)) == n and gaps.max() <= limit+1e-10, f)
            summary.update(mean_abs_gap=gaps.mean(), max_gap=gaps.max())
            for u, v in zip(i, j, strict=True):
                out["pairs"].append(dict(family=f, view=view, sa_row=u+1, control_row=v+1,
                                         sa_nn=nn[0][u], control_nn=nn[1][v]))
        out["summary"].append(summary)
    return f, k, nn, own, ref_q


def uncertainty(job):
    f, k, nn, own, target = job
    rng = np.random.default_rng([SEED, int(k[2:])])
    draws = np.empty((REPLICATES, len(LIMITS), 2))
    for b in range(REPLICATES):
        # Sort sampled indices for stable tie breaking. Retain all five outputs in a sampled chain.
        left = np.sort((rng.integers(30, size=(30, 1))*5 + np.arange(5)).ravel())
        right = np.sort(rng.integers(N, size=N))
        for j, limit in enumerate(LIMITS):
            groups = match(*nn, left, right, limit)
            errors = [np.mean(abs(within(ids, group)[0] - target)) for ids, group in zip(own, groups)]
            draws[b, j] = len(groups[0]), errors[1]-errors[0]
    rows = []
    for j, limit in enumerate(LIMITS):
        sizes, scores = draws[:, j].T
        lo, med, hi = np.nanpercentile(scores, [2.5, 50, 97.5])
        rows.append(dict(family=f, view=f"within_{limit}pp", reps=REPLICATES,
                         defined=np.isfinite(scores).sum(), inadequate=(sizes < MINIMUM).sum(),
                         fraction_inadequate=(sizes < MINIMUM).mean(), n_median=np.median(sizes),
                         advantage_lo=lo, advantage_median=med, advantage_hi=hi))
    return rows


def decision(summary):
    rows = []
    for limit in LIMITS:
        view = f"within_{limit}pp"
        include = [r for r in summary if r["view"] == view and r["eligible"]]
        x = np.array([r["advantage"] for r in include])
        median = np.median(x) if len(x) else np.nan
        least = min(np.median(np.delete(x, i)) for i in range(len(x))) if len(x) >= 2 else np.nan
        rows.append(dict(view=view, eligible=len(x), sa_positive=sum(x > 0), median_advantage=median,
                         minimum_loo_median=least, positional_positive=sum(r["tv_advantage"] > 0 for r in include),
                         apc_positive=sum(r["apc_advantage"] > 0 for r in include),
                         numerical_criteria_met=int(len(x) >= 6 and median >= 2 and least > 0)))
    return rows


def run():
    from concurrent.futures import ProcessPoolExecutor
    out = {name: [] for name in ("stored", "summary", "measures", "percentiles", "pairs")}
    replay = inputs()
    jobs = [compare_family(r, replay, out) for r in families()]
    for name, rows in out.items():
        write(name, rows)
    write("decision", decision(out["summary"]))
    write("inputs", [dict(file=k, sha256=v) for k, v in sorted(INPUTS.items())])
    print("Point estimates saved. Resampling chains and independent controls.", flush=True)
    with ProcessPoolExecutor(max_workers=4) as pool:
        write("uncertainty", [row for batch in pool.map(uncertainty, jobs) for row in batch])
    print("Completed all eight families.")


if __name__ == "__main__":
    run()

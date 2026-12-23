"""Aggregate checks on the eight saved families. Writes no individual sequences."""

import shutil
import subprocess
from statistics import median

import numpy as np

from records import (ALPHABET, BASELINES, CODE, SEEDS, families, fasta, provenance,
                     read, require, residues, save, table)

METHODS = ("Stored", "SA generation", "SA retrieval", "Potts", "HMM emit", "EvoDiff", "MSA Transformer")
FILES = ("stored", "sa_generation", "sa_retrieval", "potts", "hmm", "evodiff", "msat")
Q = len(ALPHABET)
GAP = Q
REPS = 99
CODES = np.full(256, GAP, dtype=np.int32)
CODES[list(ALPHABET.encode())] = np.arange(Q)


def inputs(k, length, depth):
    data = {}
    for i, (name, file) in enumerate(zip(METHODS, FILES, strict=True)):
        base = SEEDS if i < 3 else BASELINES
        # The Transformer archive reuses some headers. Keep every row in its original order.
        entries = fasta(base / k / (file + "_sequences.fasta"), duplicate_names=(file == "msat"))
        seqs = [s for _, s in entries]
        if len(dict(entries)) != len(entries):
            require(len(set(seqs)) == len(entries), (k, name, "check duplicate headers"))
            print(k, name, len(dict(entries)), "unique headers for", len(entries), "distinct sequences")
        require(len(seqs) == (depth if i == 0 else 150), (k, name, len(seqs)))
        if i < 3:
            require(all(len(s) == length for s in seqs), (k, name, "unexpected length"))
        data[name] = seqs
    return data


def matrix(seqs):
    width = len(seqs[0])
    require(all(len(s) == width for s in seqs), "Ragged alignment")
    return CODES[np.frombuffer("".join(seqs).encode(), dtype=np.uint8)].reshape(len(seqs), width)


def common_profile(k, data):
    # All methods pass through the same existing profile, including the stored control.
    profile = BASELINES / k / f"{k}.hmm"
    width = int(next(x.split()[1] for x in read(profile).splitlines() if x.startswith("LENG ")))
    seqs = [residues(s) for group in data.values() for s in group]
    payload = "".join(f">{i}\n{s}\n" for i, s in enumerate(seqs))
    result = subprocess.run(["hmmalign", "--outformat", "A2M", profile, "-"],
                            text=True, input=payload, capture_output=True, check=True)
    rows = []
    for i, rec in enumerate(result.stdout.split(">")[1:]):
        header, *lines = rec.splitlines()
        full = "".join(lines)
        require(header.strip() == str(i) and residues(full.upper()) == seqs[i], (k, i))
        # A2M uses lowercase for insertions. Retain only profile match columns.
        aligned = "".join(c for c in full if c.isupper() or c == "-")
        require(len(aligned) == width, (k, i, width))
        rows.append(aligned)
    require(len(rows) == len(seqs), k)
    boundaries = np.cumsum([len(v) for v in data.values()])[:-1]
    return dict(zip(data, np.split(matrix(rows), boundaries), strict=True))


def pooled_kl(reference, samples):
    def distribution(seqs):
        counts = np.bincount(CODES[np.frombuffer("".join(seqs).encode(), np.uint8)],
                             minlength=Q+1)[:Q]
        freq = counts / counts.sum() + 1e-10
        return freq / freq.sum()
    p, q = distribution(reference), distribution(samples)
    return float(p @ np.log(p/q))


def composition(family, length, data, old):
    rows = []
    reference = data["Stored"]
    unique_stored = {residues(seq) for seq in reference}
    for method, seqs in list(data.items())[1:]:
        native = [residues(s) for s in seqs]
        padded = [length - len(s) for s in native if len(s) < length]
        cut = [len(s) - length for s in native if len(s) > length]
        legacy = [s[:length].ljust(length, "A") for s in native]
        replay = pooled_kl(reference, legacy)
        archived = old.get((family, method))
        if archived is not None:
            if (family, method) == ("Defensin_beta", "MSA Transformer"):
                require(abs(pooled_kl(reference, legacy[:111]) - archived) < 1e-10, family)
            else:
                require(abs(replay - archived) < 1e-10, (family, method, replay, archived))
        rows.append(dict(family=family, method=method, n=len(native), columns=length,
                         distinct=len(set(native)), exact_stored=sum(s in unique_stored for s in native),
                         padded=len(padded), median_added=median(padded) if padded else "",
                         cut=len(cut), median_removed=median(cut) if cut else "",
                         archived_kl=archived, replay_kl=replay, native_kl=pooled_kl(reference, native)))
    return rows


def pairwise(a, b):
    # Divide only by sites with standard residues in both rows. Zero overlap is undefined.
    ids = np.full((len(a), len(b)), np.nan)
    coverage = np.zeros_like(ids)
    differences = np.full_like(ids, np.inf)
    for j, row in enumerate(a):
        mask = (row != GAP) & (b != GAP)
        n = mask.sum(axis=1)
        diff = ((row != b) & mask).sum(axis=1)
        coverage[j] = n / a.shape[1]
        ok = n > 0
        ids[j, ok] = (n[ok] - diff[ok]) / n[ok]
        differences[j, ok] = diff[ok]
    return ids, coverage, differences


def identity(family, view, sets):
    rows = []
    ref = sets["Stored"]
    for method, other in sets.items():
        own, cov, diff = pairwise(other, other)
        pair = own[np.triu_indices(len(own), 1)]
        if method == "Stored":
            np.fill_diagonal(own, np.nan)
            np.fill_diagonal(diff, np.inf)
            cross = own
        else:
            cross, cov, diff = pairwise(other, ref)
        ok = np.isfinite(cross).any(axis=1)
        indices = np.nanargmax(cross[ok], axis=1)
        nn = cross[ok][np.arange(ok.sum()), indices]
        overlap = cov[ok][np.arange(ok.sum()), indices]
        if method == "Stored":
            low, high = nn.min(), nn.max()
        # Check the near-copy count at two overlap thresholds. Keep excluded rows visible.
        sensitivity = {}
        for threshold in (80, 90):
            comparable = (cov >= threshold/100) & np.isfinite(cross)
            identifiable = comparable.any(axis=1)
            best = np.where(comparable, cross, -np.inf).max(axis=1)[identifiable]
            sensitivity[f"eligible_{threshold}"] = len(best)
            sensitivity[f"above_90_at_{threshold}"] = sum(best > .90)
        q25, q50, q75 = np.nanquantile(pair, [.25, .5, .75])
        rows.append(dict(family=family, view=view, method=method, rows=len(other),
                         n_nn=len(nn), columns=other.shape[1], occupancy=(other != GAP).mean(),
                         pair_mean=np.nanmean(pair), pair_q25=q25, pair_median=q50, pair_q75=q75,
                         nn_mean=nn.mean(), nn_min=nn.min(), nn_max=nn.max(),
                         median_nn_overlap=np.median(overlap), nn_above_80=sum(nn > .80),
                         nn_above_90=sum(nn > .90), within_two=sum(diff[ok].min(axis=1) <= 2),
                         below_stored_min=sum(nn < low), above_stored_max=sum(nn > high),
                         **sensitivity))
    return rows


def mutual_information(a):
    """Table S17 complete-pair convention with the same marginal and joint pseudocounts."""
    n, length = a.shape
    first, second = np.triu_indices(length, 1)
    scores = np.empty(len(first))
    count = np.arange(n+1)
    # One pseudocount per marginal bin gives 1/20 per cell of the joint distribution.
    def xlogx(x):
        return x * np.log(x)
    margin = xlogx(count + 1.)
    joint = xlogx(count + 1./Q)
    cells = Q * Q
    for start in range(0, len(first), 1024):
        block = slice(start, start + 1024)
        x, y = a[:, first[block]].T, a[:, second[block]].T
        size = len(x)
        # Discard the extra bin for incomplete pairs before computing both margins.
        ix = np.where((x == GAP) | (y == GAP), cells, Q*x + y)
        ix += (cells+1) * np.arange(size, dtype=np.int32)[:, None]
        counts = np.bincount(ix.ravel(), minlength=size*(cells+1)).reshape(size, cells+1)
        observed = counts[:, :cells].reshape(size, Q, Q)
        total = observed.sum(axis=(1, 2)) + Q
        h = joint[observed].sum(axis=(1, 2))
        h -= margin[observed.sum(axis=1)].sum(axis=1)
        h -= margin[observed.sum(axis=2)].sum(axis=1)
        scores[block] = np.maximum(0., h/total + np.log(total))

    # Use off-diagonal row and grand means. Retain negative values after correction.
    row_sum = np.bincount(first, scores, minlength=length) + np.bincount(second, scores, minlength=length)
    row_mean = row_sum / (length-1)
    require(scores.mean() > 0, "APC undefined for zero mean information")
    return scores, scores - row_mean[first]*row_mean[second]/scores.mean()


def correlations(reference, other):
    return [float(np.corrcoef(r, m)[0, 1]) for r, m in zip(reference, other, strict=True)]


def covariation(family, view, sets, saved, rng):
    reference = mutual_information(sets["Stored"])
    rows = []
    for method, a in list(sets.items())[1:]:
        raw, corrected = correlations(reference, mutual_information(a))
        row = dict(family=family, view=view, method=method, raw_r=raw, apc_r=corrected,
                   null_reps="", null_raw_median="", null_apc_lo="", null_apc_median="", null_apc_hi="")
        if method == "SA generation":
            if view == "original":
                require(abs(raw - saved[family]) < 1e-9, (family, "Table S17 replay", raw))
            # Each column reorders the 30 chains, preserving the five rows within each chain.
            blocks = a.reshape(30, 5, -1)
            order = np.broadcast_to(np.arange(30)[:, None], (30, a.shape[1]))
            null = []
            for _ in range(REPS):
                indices = rng.permuted(order, axis=0)
                shuffled = np.take_along_axis(blocks, indices[:, None, :], axis=0)
                null.append(correlations(reference, mutual_information(shuffled.reshape(a.shape))))
            lo, mid, hi = np.quantile(np.array(null)[:, 1], [.025, .5, .975])
            row.update(null_reps=REPS, null_raw_median=np.median(np.array(null)[:, 0]),
                       null_apc_lo=lo, null_apc_median=mid, null_apc_hi=hi)
        rows.append(row)
    return rows


def run():
    require(shutil.which("hmmalign"), "hmmalign required for the common alignment sensitivity")
    s17 = {r["Family"]: float(r["MI_corr"]) for r in table(BASELINES / "permuted_alignment_results.csv")
           if r["Method"] == "SA (real)"}
    baseline = {(r["Family"], r["Method"]): float(r["KL_mean"])
                for r in table(CODE / "baselines/results/baseline_comparison.csv")}
    comp, ids, mi = [], [], []
    for rec in families():
        family, k = rec["Family"], rec["PfamID"]
        length = int(rec["L"])
        data = inputs(k, length, int(rec["K"]))
        comp.extend(composition(family, length, data, baseline))
        # Potts output omitted terminal gaps only. Internal columns were preserved.
        original = {m: matrix([s.ljust(length, "-") for s in data[m]]) for m in METHODS[:4]}
        for j, (view, sets) in enumerate([("original", original), ("profile", common_profile(k, data))]):
            rng = np.random.default_rng([20261222, int(k[2:]), j])
            ids.extend(identity(family, view, sets))
            mi.extend(covariation(family, view, sets, s17, rng))
            print(family, view, "checked", flush=True)
    save("composition", comp)
    save("identity", ids)
    save("covariation", mi)
    provenance("sequence")


if __name__ == "__main__":
    run()

"""Verify audit inputs, numerical conventions and the counts used in the review note."""

from hashlib import sha256
from itertools import combinations

import numpy as np

from compare_sequences import GAP, Q, matrix, mutual_information, pairwise
from records import OUT, ROOT, require, table


def check_information():
    # Compute frequencies directly to test the entropy shortcut, gap exclusions and APC.
    sample = np.random.default_rng(317).integers(Q + 1, size=(41, 47), dtype=np.int32)
    sample[:20, 0] = GAP
    observed, corrected = mutual_information(sample)
    width = sample.shape[1]
    expected = np.zeros((width, width))
    for i, j in combinations(range(width), 2):
        counts = np.full((Q, Q), 1./Q)
        for first, second in sample[:, [i, j]]:
            if GAP not in (first, second):
                counts[first, second] += 1.
        p = counts / counts.sum()
        independent = np.outer(p.sum(axis=1), p.sum(axis=0))
        expected[i, j] = expected[j, i] = np.sum(p * np.log(p / independent))
    upper = np.triu_indices(width, 1)
    row = expected.sum(axis=1) / (width-1)
    adjustment = np.outer(row, row) / expected[upper].mean()
    np.testing.assert_allclose(observed, expected[upper], atol=1e-12, rtol=0)
    np.testing.assert_allclose(corrected, (expected-adjustment)[upper], atol=1e-12, rtol=0)


def check_identity():
    # Ignore dot gaps, hyphens and ambiguous symbols, and leave empty overlap undefined.
    x = matrix(["A.-CB", "-----"])
    ids, coverage, differences = pairwise(x, matrix(["A..CB", "A.-D~"]))
    np.testing.assert_allclose(ids, [[1, .5], [np.nan, np.nan]], equal_nan=True)
    np.testing.assert_allclose(coverage, [[.4, .4], [0, 0]])
    np.testing.assert_array_equal(differences[0], [0, 1])


def check_outputs():
    for manifest in ("structure_inputs", "sequence_inputs", "evidence_inputs"):
        for r in table(OUT / f"{manifest}.csv"):
            require(sha256((ROOT / r["file"]).read_bytes()).hexdigest() == r["sha256"], r["file"])
    for label, n in (("historical_observations", 2352), ("gate_a", 32), ("composition", 48),
                     ("identity", 88), ("covariation", 72), ("scaling", 5), ("assays", 6)):
        require(len(table(OUT / f"{label}.csv")) == n, label)
    for method, counts in [("SA generation", (1, 1, 1200)), ("Potts", (309, 309, 1200))]:
        rows = [r for r in table(OUT / "identity.csv") if r["method"] == method and r["view"] == "original"]
        fields = ("nn_above_90", "above_90_at_80", "eligible_80")
        require(tuple(sum(int(r[k]) for r in rows) for k in fields) == counts, method)
    for view, count in [("original", 6), ("profile", 5)]:
        rows = [r for r in table(OUT / "covariation.csv")
                if r["method"] == "SA generation" and r["view"] == view]
        require(sum(float(r["apc_r"]) > float(r["null_apc_hi"]) for r in rows) == count, view)
    for row in table(OUT / "assays.csv"):
        require(float(row["chain_lo_pp"]) <= float(row["difference_pp"]) <= float(row["chain_hi_pp"]),
                row["comparison"])


if __name__ == "__main__":
    check_information()
    check_identity()
    check_outputs()
    print("Audit inputs, identity, direct information calculation and output checks passed.")

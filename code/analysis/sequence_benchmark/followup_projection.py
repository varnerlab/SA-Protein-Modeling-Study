"""Decompose gap counts on the paired bootstrap and record the smallest centered norm per fold."""

import sys
from pathlib import Path

import numpy as np

from census import check, read
from followup_gaps import REPORT, reference, verified
from intact import save, table


def inspect(folder, row, reported):
    train, _, cols, models = verified(folder, row)
    # Count how often each observed row supplied the direct resampling control.
    counts, _ = models["resample"][1]
    sizes = np.count_nonzero(train, axis=1)
    exact = (counts == np.diag(models["resample"][0][1])[:, None]) & (counts == sizes)
    check(exact.any(1).all(), "missing paired row")
    repeats = np.bincount(exact.argmax(1), minlength=len(train))
    missing = train[:, cols] == 0
    weights = repeats[:, None]*missing
    check(weights.sum() == int(reported["gaps"]), "gap denominator")

    # Recover the archived principal subspace independently using the centered row Gram matrix.
    block = (train[:, cols, None] == np.arange(1, 21)).reshape(len(train), -1).astype(float)
    center = block.mean(0)
    residual = block-center
    _, vectors = np.linalg.eigh(residual @ residual.T)
    basis = vectors[:, -int(row["dim"]):]
    projected = basis @ (basis.T @ residual)
    values = dict(pfam=row["pfam"], panel=row["panel"], fold=row["fold"], gaps=int(weights.sum()))
    for label, matrix in [("full", residual), ("retained", projected)]:
        lengths = np.linalg.norm(matrix, axis=1)
        values[label+"_min_norm"] = float(np.min(lengths))
        for key, scale in (("raw", np.ones(len(lengths))), ("unit", lengths+1.e-12)):
            # Compare the largest channel with the historical gap cutoff only at formerly missing cells.
            largest = (center+matrix/scale[:, None]).reshape(len(train), -1, 20).max(2)
            values[label+"_"+key] = int(weights[largest >= 1.e-10].sum())
    check(values["full_raw"] == 0 and values["retained_unit"] == int(reported["filled"]),
          (row["pfam"], row["fold"], values["retained_unit"], reported["filled"]))
    return values


def main(folder):
    rows = [inspect(folder, r, g) for r, g in zip(reference(), read(REPORT/"gap_folds.csv"), strict=True)]
    save(REPORT/"projection.csv", table(rows), True)
    for panel in ("primary", "supplement"):
        group = [r for r in rows if r["panel"] == panel]
        print(panel, {k: (min if k.endswith("norm") else sum)(r[k] for r in group)
                      for k in list(rows[0])[3:]})


if __name__ == "__main__":
    main(Path(sys.argv[1]))

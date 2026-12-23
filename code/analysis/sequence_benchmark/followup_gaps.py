"""Recover gap transitions for the archived paired bootstrap without fitting a model."""

from collections import Counter, defaultdict
from pathlib import Path
import sys

import numpy as np

from benchmark_snapshot import DEST
from census import check, digest, read
from intact import BASE, OUT, save, table
from intact_run import arrays
from intact_score import N, counts

REPORT = OUT/"followup"
FILES = "bcb8336456ecf7d44fe5aa58cccf2de752f6fa8adc30c87b95e48bd33e8f6856"


def reference():
    check(digest(DEST/"archives.csv") == FILES, "archive index")
    check(digest(DEST/"members.csv") == read(DEST/"archives.csv")[0]["sha256"], "file list")
    for r in read(DEST/"members.csv"):
        if r["member"].startswith("records/reviews/sequence-benchmark/intact/"):
            check(digest(OUT.parents[1]/r["member"][8:]) == r["sha256"], r["member"])
    return read(BASE/"fits.csv")


def verified(folder, row):
    pf, j = row["pfam"], int(row["fold"])
    train, test, cols = arrays(folder, pf, j)
    fit, natural, models = counts(folder, pf, j, False)
    check(all(v == row[k] for k, v in fit.items()), (pf, j, "changed counts"))
    return train, test, cols, models


def transitions(train_sizes, raw, decoded, width):
    # Match each direct resample to its exact training row. Duplicate rows give identical comparisons.
    old = np.diag(raw[0][1]).astype(int)
    new = np.diag(decoded[0][1]).astype(int)
    match, overlap = raw[1]
    exact = (match == old[:, None]) & (overlap == match) & (match == train_sizes[None, :])
    check(np.all(exact.any(1)), "unidentified resample")
    indices = np.argmax(exact, axis=1)
    same, shared = decoded[1][:, np.arange(len(new)), indices].astype(int)
    check(np.all((decoded[1] == np.stack([same, shared])[:, :, None]) | ~exact), "duplicate mismatch")
    gained, lost = new-shared, old-shared
    check(np.all((gained >= 0) & (lost >= 0) & (shared >= same) & (old+gained <= width)), "gap accounting")
    return dict(rows=len(new), original=int(old.sum()), gaps=int((width-old).sum()),
                filled=int(gained.sum()), lost=int(lost.sum()), changed_label=int((shared-same).sum()),
                longer=int((new > old).sum()), shorter=int((new < old).sum()),
                identical=int(((old == same) & (new == same)).sum()), output=int(new.sum()))


def main(folder):
    agg = defaultdict(Counter)
    rows = []
    sites = {(r["pfam"], r["method"]): int(r["occupied"]) for r in read(BASE/"lengths.csv")}
    for r in reference():
        train, _, cols, models = verified(folder, r)
        before, after = models["resample"], models["reconstructed"]
        data = transitions(np.count_nonzero(train, axis=1), before, after, len(cols))
        pf = r["pfam"]
        rows.append(dict(pfam=pf, panel=r["panel"], fold=r["fold"], **data))
        agg[r["panel"], pf].update(data)
    families, panels = [], defaultdict(Counter)
    for (panel, pf), a in agg.items():
        check(a["rows"] == 5*N and a["original"] == sites[pf, "resample"]
              and a["output"] == sites[pf, "reconstructed"], pf)
        families.append(dict(panel=panel, pfam=pf, **a))
        panels[panel].update(a)
    save(REPORT/"gap_folds.csv", table(rows), True)
    save(REPORT/"gap_families.csv", table(families), True)
    save(REPORT/"gap_totals.csv", table([dict(panel=p, **v) for p, v in panels.items()]), True)
    for panel, a in panels.items():
        print(panel, dict(a), a["filled"]/a["gaps"])


if __name__ == "__main__":
    main(Path(sys.argv[1]))

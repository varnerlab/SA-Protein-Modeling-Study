"""Compare held-out column associations with the archived empirical profile control."""

import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from additional import pair_counts, profile
from census import check, digest, read
from followup_gaps import reference, REPORT
from intact import BASE, save, table
from intact_reference import normalize
from intact_run import split_inputs


def score(args):
    folder, row, natural = args
    pf, j = row["pfam"], int(row["fold"])
    check((pf, str(j)) == (natural["pfam"], natural["fold"]), "reference order")
    train, test = split_inputs(folder, pf, j)
    mask = (5*np.count_nonzero(train, 0) >= 4*len(train)) & (5*np.count_nonzero(test, 0) >= 4*len(test))
    check(int(mask.sum()) == int(natural["sites"]), (pf, j))
    path = folder/"additional"/f"{pf}-{j}-profile.npz"
    check(digest(path) == row["profile_sha256"], path)
    labels, inserted, extra = profile(train, "--pnone")
    with np.load(path) as saved:
        for key, other in [("within", labels), ("training", train), ("testing", test)]:
            check(np.array_equal(pair_counts(labels, other), saved[key]), (pf, j, key))
        check((inserted, extra) == (int(saved["inserted"]), int(saved["extra"])), path)
    target = normalize(np.asfortranarray(test[:, mask]))
    raw, apc = np.sum(normalize(np.asfortranarray(labels[:, mask]))*target, axis=1)
    check(np.isfinite([raw, apc]).all(), (pf, j))
    return dict(pfam=pf, fold=j, raw=raw, apc=apc)


def main(folder):
    jobs = [(folder, r, ref) for r, ref in zip(reference(), read(BASE/"reference_folds.csv"), strict=True)]
    with ProcessPoolExecutor(5) as pool:
        results = list(pool.map(score, jobs, chunksize=4))
    save(REPORT/"profile_folds.csv", table(results), True)
    print(len(results), "profile comparisons reproduced.")


if __name__ == "__main__":
    main(Path(sys.argv[1]))

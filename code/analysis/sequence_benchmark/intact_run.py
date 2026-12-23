"""Replay the existing anonymous comparisons with the verified 135-family input manifest."""

import argparse
import subprocess
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
from unittest.mock import patch

import numpy as np

import additional
import potts
from census import check, digest, read
from intact import DATA, verify

LOCK = "94ae69403f2ee06528eb3986b651607cce1c232002aa22b66d746033c26eccba"


@lru_cache(None)
def locked():
    check(digest(DATA/"inputs.csv") == LOCK, "intact input manifest")
    return {r["pfam"]: r for r in read(DATA/"inputs.csv")}


def arrays(folder, pf, fold):
    row = locked()[pf]
    file = folder/"inputs"/(pf+".bin")
    check(digest(file) == row["sha256"], file)
    raw = np.fromfile(file, np.uint8).reshape((int(row["rows"]), int(row["width"])), order="F")
    test = np.array(row["folds"].split(), int) == fold
    cols = np.flatnonzero(raw[~test].any(0))
    check(0 < test.sum() and 2 <= (~test).sum() <= 80 and 0 < len(cols) <= 603, pf)
    return raw[~test], raw[test], cols


def split_inputs(folder, pf, fold):
    train, test, cols = arrays(folder, pf, fold)
    # No test-only column can contribute to an output match. Scoring uses full test lengths.
    return train[:, cols].copy(), test[:, cols].copy()


def job(args):
    # Each job handles one fixed fold. Change only the data reader in the archived drivers.
    folder, pf, fold = args
    with patch.object(potts, "split_inputs", split_inputs):
        potts.job(folder, pf, fold)
    with patch.object(additional, "split_inputs", split_inputs):
        errors = additional.job(args)
    check(not errors, errors)
    return pf, fold


def run(folder, workers):
    verify(scratch=folder)
    checks = [(potts.SOURCE, "54d3bee4f8acf4ba094ff37306fe68a3ba6e0dc489e04c19b29bd1a992b88ff4"),
              (Path(potts.__file__), "205b6531b925da9d8983713cfc923d9df698f1a60840a2a4bf700b7976d6f331"),
              (Path(additional.__file__), "eb727fd71cf898de5b5f24a0d0d807713eb48b19d06cf94c5dd29694c642f996")]
    for source, key in checks:
        check(digest(source) == key, source)
    work = [(folder, pf, j) for pf in locked() for j in range(1, 6)]
    work.sort(key=lambda x: -int(locked()[x[1]]["width"]))
    for name in ("additional", "potts"):
        (folder/name).mkdir(exist_ok=False)
    # Expand only the fixed array bound to the largest observed training width.
    source = potts.SOURCE.read_text()
    check(source.count("353") == 4, "archived width limit")
    subprocess.run(["clang++", "-x", "c++", "-std=c++17", "-O3", "-dynamiclib", "-",
                    "-o", folder/"potts_counts.dylib"], input=source.replace("353", "603").encode(), check=True)
    with ProcessPoolExecutor(workers) as pool:
        for i, result in enumerate(pool.map(job, work), 1):
            if i % 50 == 0 or i == len(work):
                print(i, "of", len(work), "completed")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--workers", type=int, default=12)
    args = cli.parse_args()
    run(args.folder.resolve(), args.workers)

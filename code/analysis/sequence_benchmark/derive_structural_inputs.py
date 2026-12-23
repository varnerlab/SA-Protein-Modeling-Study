"""Turn the benchmark's anonymised draws back into amino acid sequences for folding.

The benchmark fits on anonymised labels. prepare.py permutes the 20 letters independently
within every alignment column, using the same permutation for every row, so the fitted
statistics are invariant to it and the comparison never estimates global composition. The
draws evaluate.jl writes under SEQUENCE_DUMP carry those labels, not residues, so reading
them as amino acids yields sequences that look plausible and mean nothing.

Structure prediction is not invariant to the relabeling. This module rebuilds each column's
permutation from the same seeded stream prepare.py used, inverts it at the columns the fold
retained, and writes real residues.

The resample control is the check. Those draws are training rows drawn with replacement, so
reversing them has to return rows of the source alignment exactly. Every family is verified
that way before anything is written, and the run fails if one does not.
"""

import argparse
import collections
import csv
import hashlib
import os
import random
from pathlib import Path

from census import LETTER, OUT, check, families, parse, read

SEED = "site-labels-v1|"

# The shape evaluate.jl produces. METHODS is its own METHODS tuple in the same order, and the
# counts follow run_pfam_families.jl: 30 chains of 5 retained samples over 5 partitions.
METHODS = ("SA", "consensus_noise", "convex", "reconstructed", "resample", "independent")
DRAWS_PER_FOLD = 150
SAMPLES_PER_CHAIN = 5
FOLDS = 5

# The inputs evaluate.jl pins before it fits. Reversing a draw proves nothing about which
# cohort or partition produced it, so the same digests are required here.
LOCKED = {"coded_inputs.csv":
          "e9737bc2a1f307cdb7228601b4b6b628ab807a64b2cceb52b97842351f76ed54",
          "partitions.csv":
          "6c834ced45a364f389c7c4b96c31086d117103f76e94b6945ca6f87d9ab7403b"}


def digest_file(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def inverse_permutations(pfam, sequences):
    """Rebuild prepare.py's per-column label permutations and invert them.

    The stream is seeded per family and advanced one column at a time, so the columns have to
    be walked in order even when only some are retained.
    """
    rng = random.Random(SEED + pfam)
    result = []
    for column in zip(*sequences, strict=True):
        labels = dict(zip(LETTER, rng.sample(range(1, 21), 20)))
        result.append({code: letter for letter, code in labels.items()})
    return result


def source_alignment(pfam, scope):
    """Return the aligned rows of one family, in the order prepare.py read them."""
    for name, _, text, _ in families({pfam: scope[pfam]}):
        return [sequence for _, _, sequence in parse(text)]
    raise SystemExit(f"{pfam}: no alignment found")


def read_fit(path, fold):
    """Read the retained columns and training rows, checking the fit is the one expected.

    The fit records which fold it came from and how wide it is, and nothing used to compare
    those against the fold being derived, so a fit relabelled from one fold to another passed
    unnoticed.
    """
    row = next(iter(csv.DictReader(open(path))))
    columns = [int(c) for c in row["columns"].split()]
    kept = [int(k) for k in row["kept"].split()]
    check(int(row["fold"]) == fold,
          f"{path}: records fold {row['fold']} while deriving fold {fold}")
    check(int(row["width"]) == len(columns),
          f"{path}: records width {row['width']} against {len(columns)} retained columns")
    check(len(kept) == len(set(kept)), f"{path}: a training row appears twice")
    return columns, kept


def restore(sequence, columns, inverse):
    """Map one dumped draw back to residues, leaving unsupported positions as gaps."""
    out = []
    for position, character in enumerate(sequence):
        if character == "-":
            out.append("-")
            continue

        # evaluate.jl wrote the label through AA_ALPHABET, which is LETTER in the same order -
        code = LETTER.index(character) + 1
        out.append(inverse[columns[position] - 1][code])
    return "".join(out)


def normalise(sequence):
    """Reduce a source row to what the benchmark can represent.

    prepare.py codes a letter outside the 20 standard residues as 21, and evaluate.jl maps
    every code above the alphabet to zero, so an unknown residue reaches the draws as a gap
    and cannot be told apart from one. Seven of the 135 families carry such letters. Folding
    those positions as gaps drops them from the sequence, which the inventory records.
    """
    return "".join(c if c in LETTER else "-" for c in sequence)


def check_complete(draws, columns, pfam, fold):
    """Require a whole dump, because a partial one still reverses and still looks right.

    evaluate.jl skips a fold whose `.fit` already exists, so an interrupted run can leave a
    `.fit` with no `.sequences` beside it, and a dump truncated mid-write is still readable.
    Neither shows up in the reversal or in the resample control, so the shape of the dump is
    checked here instead of assumed.
    """
    check(len(draws) == len(METHODS) * DRAWS_PER_FOLD,
          f"{pfam} fold {fold}: {len(draws)} draws, expected "
          f"{len(METHODS) * DRAWS_PER_FOLD}")
    seen = collections.defaultdict(set)
    for draw in draws:
        check(int(draw["fold"]) == fold,
              f"{pfam} fold {fold}: a row declares fold {draw['fold']}")
        check(int(draw["width"]) == len(columns),
              f"{pfam} fold {fold}: a row declares width {draw['width']}, "
              f"but the fit retained {len(columns)} columns")
        check(len(draw["sequence"]) == len(columns),
              f"{pfam} fold {fold}: a {len(draw['sequence'])} character draw "
              f"in {len(columns)} retained columns")
        index = int(draw["draw"])
        check(index not in seen[draw["method"]],
              f"{pfam} fold {fold}: {draw['method']} draw {index} appears twice")
        seen[draw["method"]].add(index)
    check(set(seen) == set(METHODS),
          f"{pfam} fold {fold}: methods {sorted(seen)}, expected {sorted(METHODS)}")
    for method, indices in seen.items():
        check(indices == set(range(1, DRAWS_PER_FOLD + 1)),
              f"{pfam} fold {fold}: {method} is missing draws")


def verify(draws, columns, kept, inverse, rows, pfam, fold):
    """Require that the resample control returns exact rows of the source alignment."""
    training = {normalise("".join(rows[i - 1][j - 1] for j in columns)) for i in kept}
    control = [d for d in draws if d["method"] == "resample"]
    check(len(control) == DRAWS_PER_FOLD,
          f"{pfam} fold {fold}: {len(control)} resample draws to verify against, "
          f"expected {DRAWS_PER_FOLD}")
    for draw in control:
        restored = restore(draw["sequence"], columns, inverse)
        check(restored in training,
              f"{pfam} fold {fold}: a reversed resample draw is not a training row, "
              "so the column permutations are not the ones the inputs were built with")
    return len(control)


def derive(folder, destination, only):
    for name, expected in LOCKED.items():
        check(digest_file(OUT / name) == expected,
              f"{name} is not the file the fits were produced from")
    scope = {r["pfam"]: r for r in read(OUT / "cohort.csv")}
    check(scope, "the cohort is empty")
    wanted = sorted(only) if only else sorted(scope)
    for pfam in wanted:
        check(pfam in scope, f"{pfam} is not in the cohort")
    fits = Path(folder) / "fits"
    rows_out = []
    verified = 0
    for pfam in wanted:
        rows = source_alignment(pfam, scope)
        inverse = inverse_permutations(pfam, rows)
        for fold in range(1, FOLDS + 1):
            stem = fits / f"{pfam}-{fold}"
            dump = stem.with_suffix(".sequences")

            # A missing dump is a failed recovery, not a family to pass over. evaluate.jl
            # skips a fold whose .fit exists, so this is how an interrupted run presents.
            check(dump.exists(),
                  f"{pfam} fold {fold}: no .sequences file. Re-run evaluate.jl for this "
                  "family with SEQUENCE_DUMP set, after removing its .fit files")
            columns, kept = read_fit(stem.with_suffix(".fit"), fold)

            # Tie the dump to the run that wrote it. One fold's draws reverse and pass the
            # resample control just as well when substituted for another's.
            recorded = Path(str(dump) + ".sha256")
            check(recorded.exists(),
                  f"{pfam} fold {fold}: the dump carries no digest. Re-run evaluate.jl for "
                  "this family with SEQUENCE_DUMP set, after removing its .fit files")
            check(digest_file(dump) == recorded.read_text().strip(),
                  f"{pfam} fold {fold}: the dump does not match the digest written beside "
                  "it, so it is not the dump that run produced")
            draws = list(csv.DictReader(open(dump)))
            check_complete(draws, columns, pfam, fold)
            verified += verify(draws, columns, kept, inverse, rows, pfam, fold)
            for draw in draws:
                aligned = restore(draw["sequence"], columns, inverse)
                sequence = aligned.replace("-", "")

                # Only stochastic attention runs chains. The other methods draw independently,
                # so a chain number for them would invent structure the sampler never had.
                chain = ""
                if draw["method"] == "SA":
                    chain = (int(draw["draw"]) - 1) // SAMPLES_PER_CHAIN + 1
                rows_out.append([pfam, fold, draw["method"], draw["draw"], chain,
                                 aligned, sequence, len(sequence)])
        print(f"  {pfam}", flush=True)

    # Publish only once every family has passed, so a failure leaves no usable partial file -
    temporary = str(destination) + ".partial"
    with open(temporary, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["pfam", "fold", "method", "draw", "chain",
                         "aligned", "sequence", "length"])
        writer.writerows(rows_out)
    expected = len(wanted) * FOLDS * len(METHODS) * DRAWS_PER_FOLD
    check(len(rows_out) == expected,
          f"wrote {len(rows_out)} sequences, expected {expected}")
    os.replace(temporary, destination)
    print(f"\nwrote {len(rows_out)} sequences to {destination}")
    print(f"verified {verified} resample draws against the source alignments")
    print(f"covered {len(wanted)} families, {FOLDS} folds, {len(METHODS)} methods, "
          f"{DRAWS_PER_FOLD} draws each")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", help="the run folder evaluate.jl wrote, holding fits/")
    parser.add_argument("destination", help="CSV to write")
    parser.add_argument("--family", action="append", default=[],
                        help="restrict to one family, repeatable")
    args = parser.parse_args()
    derive(args.folder, args.destination, args.family)

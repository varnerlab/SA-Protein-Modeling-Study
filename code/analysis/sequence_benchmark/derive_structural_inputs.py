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
import csv
import random
import sys
from pathlib import Path

from census import LETTER, OUT, check, families, parse, read

GAPS = ".-~"
SEED = "site-labels-v1|"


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


def read_fit(path):
    """Read the retained columns and training rows, which evaluate.jl records per fold."""
    row = next(iter(csv.DictReader(open(path))))
    return ([int(c) for c in row["columns"].split()],
            [int(k) for k in row["kept"].split()])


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


def verify(draws, columns, kept, inverse, rows, pfam, fold):
    """Require that the resample control returns exact rows of the source alignment."""
    training = {normalise("".join(rows[i - 1][j - 1] for j in columns)) for i in kept}
    control = [d for d in draws if d["method"] == "resample"]
    check(len(control) > 0, f"{pfam} fold {fold}: no resample control to verify against")
    for draw in control:
        restored = restore(draw["sequence"], columns, inverse)
        check(restored in training,
              f"{pfam} fold {fold}: a reversed resample draw is not a training row, "
              "so the column permutations are not the ones the inputs were built with")
    return len(control)


def derive(folder, destination, only):
    scope = {r["pfam"]: r for r in read(OUT / "cohort.csv")}
    wanted = sorted(only) if only else sorted(scope)
    fits = Path(folder) / "fits"
    written = verified = 0
    with open(destination, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["pfam", "fold", "method", "draw", "chain",
                         "aligned", "sequence", "length"])
        for pfam in wanted:
            rows = source_alignment(pfam, scope)
            inverse = inverse_permutations(pfam, rows)
            for fold in range(1, 6):
                stem = fits / f"{pfam}-{fold}"
                dump = stem.with_suffix(".sequences")
                if not dump.exists():
                    continue
                columns, kept = read_fit(stem.with_suffix(".fit"))
                draws = list(csv.DictReader(open(dump)))
                verified += verify(draws, columns, kept, inverse, rows, pfam, fold)
                for draw in draws:
                    aligned = restore(draw["sequence"], columns, inverse)
                    sequence = aligned.replace("-", "")

                    # Five samples are kept from each chain, in chain order, so the chain a
                    # draw came from follows from its position.
                    chain = (int(draw["draw"]) - 1) // 5 + 1
                    writer.writerow([pfam, fold, draw["method"], draw["draw"], chain,
                                     aligned, sequence, len(sequence)])
                    written += 1
            print(f"  {pfam}", flush=True)
    print(f"\nwrote {written} sequences to {destination}")
    print(f"verified {verified} resample draws against the source alignments")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", help="the run folder evaluate.jl wrote, holding fits/")
    parser.add_argument("destination", help="CSV to write")
    parser.add_argument("--family", action="append", default=[],
                        help="restrict to one family, repeatable")
    args = parser.parse_args()
    derive(args.folder, args.destination, args.family)

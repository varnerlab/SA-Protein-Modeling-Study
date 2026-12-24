#!/usr/bin/env python3
"""Fix the order the panel is folded in, before anything is folded.

The canonical manifest is grouped by method: both generated arms are written for every
family, and every natural control afterwards. Folding in that order means the natural
controls do not begin until about four fifths of the way through, so for most of the run no
family holds all three of its groups. A review simulated it and found that roughly 99
inference hours elapse before the first family is complete across five splits and three
groups.

That matters because the panel has a cutoff. A run stopped at its cutoff in manifest order
yields a great many half-finished families and almost no complete ones, which is the least
useful shape a partial result can take. Folding entry by entry instead means an interruption
leaves a prefix of whole families, and the primary analysis has something to stand on.

The unit is the experimental entry, not the family, because the uncertainty calculation
resamples entries. Two families share deposition 8A3D and must therefore be folded together:
splitting them across a cutoff would leave a resampling unit half measured.

The order is drawn from a recorded seed and written down before scoring, so which families
complete is settled in advance rather than by anything observed while the run proceeds. This
script does not alter the canonical manifest. It writes a second file holding the same rows
in folding order, and it verifies that the two hold exactly the same observations.
"""

import argparse
import csv
import hashlib
import random
import sys
from collections import defaultdict

SEED = "execution-order-2026-12-24"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read_rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def entry_of(decisions):
    """Map each family to its experimental entry, with families sharing one entry joined.

    A family whose entry is absent folds as its own unit: it still needs predicting, it
    simply contributes no resampling unit of its own.
    """
    entry = {}
    for row in decisions:
        pdb = (row.get("pdb") or "").strip().lower()
        entry[row["pfam"]] = pdb if pdb and pdb != "na" else f"no-reference:{row['pfam']}"
    return entry


def order(rows, entry, seed):
    """Group observations by entry, then shuffle the entries under the seed."""
    groups = defaultdict(list)
    missing = set()
    for row in rows:
        key = entry.get(row["pfam"])
        if key is None:
            missing.add(row["pfam"])
            key = f"unmapped:{row['pfam']}"
        groups[key].append(row)
    check(not missing,
          f"{len(missing)} families are not in the reference decisions: {sorted(missing)[:5]}")

    keys = sorted(groups)
    random.Random(seed).shuffle(keys)

    # Within an entry, fold the shortest sequences first. A sequence that fails for a
    # structural reason tends to be a long one, and finding that out early in an entry costs
    # less than finding it out after its whole budget is spent.
    out = []
    for position, key in enumerate(keys, start=1):
        block = sorted(groups[key], key=lambda r: (int(r["length"]), r["record_id"]))
        for row in block:
            out.append((position, key, row))
    return out, keys


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("panel", help="the canonical panel manifest, left unchanged")
    parser.add_argument("decisions", help="reference decisions, for the entry of each family")
    parser.add_argument("destination", help="manifest to write in folding order")
    parser.add_argument("--seed", default=SEED)
    args = parser.parse_args()

    rows = read_rows(args.panel)
    check(rows, "the panel manifest is empty")
    entry = entry_of(read_rows(args.decisions))
    ordered, keys = order(rows, entry, args.seed)

    check(len(ordered) == len(rows),
          f"ordering produced {len(ordered)} rows from {len(rows)}")
    check({r["record_id"] for _, _, r in ordered} == {r["record_id"] for r in rows},
          "the ordered manifest does not hold the same observations as the panel")

    fields = list(rows[0]) + ["execution_position", "experimental_entry"]
    with open(args.destination, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for position, key, row in ordered:
            writer.writerow({**row, "execution_position": position,
                             "experimental_entry": key})

    digest = hashlib.sha256(open(args.destination, "rb").read()).hexdigest()
    print(f"wrote {len(ordered)} observations to {args.destination}")
    print(f"  seed {args.seed}")
    print(f"  {len(keys)} folding units over {len({r['pfam'] for r in rows})} families")
    print(f"  sha256 {digest}")

    shared = [k for k in keys if sum(1 for f, e in entry.items() if e == k) > 1]
    for key in shared:
        fams = sorted(f for f, e in entry.items() if e == key)
        print(f"  shared entry {key} folds {fams} together at position {keys.index(key)+1}")
    print(f"  first unit folds {sum(1 for p, _, _ in ordered if p == 1)} observations")
    return 0


if __name__ == "__main__":
    sys.exit(main())

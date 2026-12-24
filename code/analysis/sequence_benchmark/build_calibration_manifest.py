#!/usr/bin/env python3
"""Draw the timing calibration sample the pilot's length coverage left out.

The pilot folded 438 observations and measured nothing between 156 and 333 residues, because
its six families were chosen to exercise accounting cases rather than to span length. That
interval carries most of the panel's projected cost, so a schedule built on the pilot alone
extrapolates across the part that matters. This script draws a stratified sample from the
gap, from inputs that are already in the panel.

The sample is not a separate experiment. Every observation it draws is an ordinary panel
observation folded under the production configuration, so its predictions are kept and
counted once, exactly as the pilot's are. The only thing that distinguishes it is that it is
folded first, to measure the cost model where the pilot is silent.

Observations are emitted in randomised blocks, one from each band per block, so that drift
over the run cannot be mistaken for a length effect: if the machine slows under other load,
it slows across all five bands within a block rather than across one band at the end.

The seed is written into every row of the output so the draw can be reproduced.
"""

import argparse
import csv
import hashlib
import random
import sys

# The gap the pilot left. The bands are not equal in workload and should not be read as a
# general timing law: the panel holds 1,395 pending predictions in 220-259 residues and 46 in
# 300-333, so the top band corrects under two hours while its neighbour corrects thirty-four.
# They exist to give the gap measured coverage, not to weight it.
BANDS = ((156, 179), (180, 219), (220, 259), (260, 299), (300, 333))
PER_BAND = 4
SEED = "calibration-2026-12-24"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read_rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def already_folded(paths):
    """Digests of sequences a completed run has already predicted.

    Re-timing a cached sequence would measure the cache, not the model.
    """
    seen = set()
    for path in paths:
        for row in read_rows(path):
            digest = row.get("clean_sha256") or row.get("expected_clean_sha256")
            check(digest, f"{path} carries no sequence digest")
            seen.add(digest)
    return seen


def band_of(length):
    for low, high in BANDS:
        if low <= length <= high:
            return (low, high)
    return None


def draw(panel, exclude, seed):
    """Take PER_BAND observations from each band, spreading across families and splits."""
    rng = random.Random(seed)
    pools = {b: [] for b in BANDS}
    for row in panel:
        if row["expected_clean_sha256"] in exclude:
            continue
        b = band_of(int(row["length"]))
        if b:
            pools[b].append(row)

    chosen = {}
    for b in BANDS:
        pool = pools[b]
        check(len(pool) >= PER_BAND,
              f"band {b[0]}-{b[1]} holds {len(pool)} candidates, fewer than {PER_BAND}")
        # Spread the draw: shuffle, then take one observation at a time from the family and
        # split least represented so far, so a band is not filled from a single family.
        rng.shuffle(pool)
        picked, used = [], {}
        for row in pool:
            if len(picked) == PER_BAND:
                break
            key = (row["pfam"], row["split"])
            if used.get(key):
                continue
            picked.append(row)
            used[key] = True
        # If distinct family and split pairs run out, fill the remainder from the shuffle.
        for row in pool:
            if len(picked) == PER_BAND:
                break
            if row not in picked:
                picked.append(row)
        chosen[b] = picked
    return chosen


def blocks(chosen, seed):
    """Interleave the bands: one observation from each band per block, order randomised."""
    rng = random.Random(seed + "|blocks")
    out = []
    for i in range(PER_BAND):
        block = [chosen[b][i] for b in BANDS]
        rng.shuffle(block)
        out.extend((i + 1, row) for row in block)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("panel", help="the manifest the panel will be folded from")
    parser.add_argument("destination", help="calibration manifest to write")
    parser.add_argument("--folded", action="append", default=[],
                        help="observations.csv of a completed run, whose sequences are "
                             "already cached and must not be re-timed. For the pilot this "
                             "excludes nothing, since the pilot holds no observation in the "
                             "gap: the same manifest is produced with or without it")
    parser.add_argument("--seed", default=SEED)
    args = parser.parse_args()

    panel = read_rows(args.panel)
    check(panel, "the panel manifest is empty")
    exclude = already_folded(args.folded)
    chosen = draw(panel, exclude, args.seed)
    ordered = blocks(chosen, args.seed)

    # The seed belongs in the file, not only on the terminal: a manifest that cannot say
    # which draw produced it cannot be checked against a rerun.
    fields = list(panel[0]) + ["calibration_block", "calibration_band", "calibration_seed"]
    with open(args.destination, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for block, row in ordered:
            b = band_of(int(row["length"]))
            writer.writerow({**row, "calibration_block": block,
                             "calibration_band": f"{b[0]}-{b[1]}",
                             "calibration_seed": args.seed})

    digest = hashlib.sha256(open(args.destination, "rb").read()).hexdigest()
    print(f"wrote {len(ordered)} observations to {args.destination}")
    print(f"  seed {args.seed}")
    print(f"  excluded {len(exclude)} already-folded sequences")
    print(f"  sha256 {digest}")
    for b in BANDS:
        rows = chosen[b]
        fams = sorted({r["pfam"] for r in rows})
        print(f"  {b[0]:>3}-{b[1]:<3} n={len(rows)} "
              f"lengths {[int(r['length']) for r in rows]} families {len(fams)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

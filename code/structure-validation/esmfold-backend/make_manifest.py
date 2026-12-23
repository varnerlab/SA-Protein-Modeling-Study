"""Build a folding manifest from the archived ESMFold predictions.

The archived observation table records a SHA-256 of each predicted sequence but not the
sequence itself, so the inputs are reconstructed here from the archived PDB files. Each
archived prediction contains exactly the residues that were sent to the retired API, which is
what a paired comparison needs.

The reconstruction is verified rather than trusted. Every archived file must parse under the
strict rules in validate.py, and the digest of every reconstructed sequence must equal the
digest the archive recorded. The whole inventory is checked before any selection happens,
because selection from a silently reduced inventory still produces a manifest of the
requested size: if the lowest-confidence prediction in a family were missing, the next one
would take its place and the result would look complete.

Two modes are available. `--mode smoke` emits the shortest archived prediction, for a first
check that the backend runs at all. `--mode gateb` emits the stratified paired sample that
the backend equivalence test needs: every family, every condition, the confidence extremes,
the cases closest to the reporting thresholds, and the longest inputs.

Usage:
    .venv/bin/python make_manifest.py --mode gateb --out gateb_inputs.csv
"""

import argparse
import collections
import csv
import os

import validate
from validate import PdbError, clean_sequence, sha256_text

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
OBSERVATIONS = os.path.join(
    REPO_ROOT, "reviews", "evidence-audit", "data", "historical_observations.csv"
)

# The archive's inventory, counted from historical_observations.csv and cross-checked against
# the 32 historical summaries that replay_structures.py verifies. These are stated here so a
# truncated or partially restored archive stops the run rather than yielding a smaller sample
# that still looks complete. Per-cell counts are not fixed: each cell holds one prediction per
# sequence in that family's seed alignment, which ranges from 37 to 50.
EXPECTED = {
    "observations": 1576,
    "distinct_sequences": 1272,
    "families": 8,
    "methods": 4,
    "cells": 32,
}

# The reporting thresholds used in the submitted manuscript. Predictions near either value
# are included deliberately, because a small backend shift there can move a reported count.
PLDDT_THRESHOLD = 70.0
TM_THRESHOLD = 0.5

# The archived all-atom confidence is recomputed from each file and must agree with the
# recorded value to within this many points. Agreement is exact in practice; the tolerance
# exists only to absorb decimal formatting in the stored table.
PLDDT_TOLERANCE_POINTS = 1e-6


def read_observations():
    """Read the archived ESMFold observations, skipping the AlphaFold2 rows."""
    with open(OBSERVATIONS, newline="") as handle:
        rows = [r for r in csv.DictReader(handle) if r["predictor"] == "ESMFold"]
    if not rows:
        raise SystemExit("no ESMFold rows found in the archived observation table")
    return rows


def annotate(rows):
    """Reconstruct and verify every archived input, refusing to drop anything silently.

    Returns the annotated rows and a list of problems. The caller decides what to do with the
    problems; nothing is discarded here. The previous version skipped a missing file or an
    empty reconstruction with `continue`, which removed the evidence that anything was wrong.
    """
    annotated, problems = [], []
    for row in rows:
        path = os.path.join(REPO_ROOT, row["file"])
        try:
            info = validate.measure_file(path)
        except PdbError as error:
            problems.append(str(error))
            continue

        if info["sequence_sha256"] != row["sequence_sha256"]:
            problems.append(
                f"{row['file']}: reconstructed digest {info['sequence_sha256'][:12]} does not "
                f"match the archived {row['sequence_sha256'][:12]}"
            )
            continue

        # The archived sequence is already clean, so cleaning must be the identity here. If it
        # is not, the reconstruction and the folding input would differ.
        clean, removed = clean_sequence(info["sequence"])
        if clean != info["sequence"]:
            problems.append(f"{row['file']}: cleaning altered the archived sequence, removed {removed}")
            continue

        recorded = float(row["plddt_all_atoms"])
        if abs(info["mean_plddt_all_atom_points"] - recorded) > PLDDT_TOLERANCE_POINTS:
            problems.append(
                f"{row['file']}: recomputed confidence {info['mean_plddt_all_atom_points']:.6f} "
                f"does not match the archived {recorded:.6f} points"
            )
            continue

        row = dict(row)
        row["sequence"] = info["sequence"]
        row["length"] = info["n_residues"]
        row["plddt"] = recorded
        row["tm"] = float(row["tm_whole_chain"]) if row["tm_whole_chain"] else None
        annotated.append(row)
    return annotated, problems


def check_inventory(rows, problems):
    """Stop unless the whole archive is present and matches its established inventory."""
    failures = list(problems)

    counts = {
        "observations": len(rows),
        "distinct_sequences": len({r["sequence_sha256"] for r in rows}),
        "families": len({r["family"] for r in rows}),
        "methods": len({r["method"] for r in rows}),
        "cells": len({(r["family"], r["method"]) for r in rows}),
    }
    for key, expected in EXPECTED.items():
        if counts[key] != expected:
            failures.append(f"expected {expected} {key}, found {counts[key]}")

    files = [r["file"] for r in rows]
    if len(set(files)) != len(files):
        repeated = sorted({f for f in files if files.count(f) > 1})
        failures.append(f"{len(repeated)} archived paths appear more than once: {repeated[:3]}")

    identifiers = [f"{r['family']}|{r['method']}|{r['index']}" for r in rows]
    if len(set(identifiers)) != len(identifiers):
        repeated = sorted({i for i in identifiers if identifiers.count(i) > 1})
        failures.append(f"{len(repeated)} observation identifiers repeat: {repeated[:3]}")

    missing_reference = [r["file"] for r in rows if not r["reference"]]
    if missing_reference:
        failures.append(f"{len(missing_reference)} rows have no reference, first {missing_reference[0]}")

    if failures:
        raise SystemExit(
            f"archive inventory check failed with {len(failures)} problems:\n  "
            + "\n  ".join(failures[:20])
            + (f"\n  ... and {len(failures) - 20} more" if len(failures) > 20 else "")
        )

    print(
        f"inventory verified: {counts['observations']} observations, "
        f"{counts['distinct_sequences']} distinct sequences, {counts['cells']} cells "
        f"({counts['families']} families x {counts['methods']} conditions), "
        f"every digest and confidence reproduced",
        flush=True,
    )


def select_gateb(rows, per_cell):
    """Choose a stratified paired sample across families, conditions and hard cases.

    Within each family and condition the selection takes the lowest and highest confidence
    prediction, the longest input, and the predictions closest to each reporting threshold,
    then fills the remainder in file order. Deliberately sampling the extremes limits what the
    result says about the population, which is why the backend check is an engineering test
    rather than a substitute for reassessing the manuscript's claims.
    """
    chosen = {}
    cells = collections.defaultdict(list)
    for row in rows:
        cells[(row["family"], row["method"])].append(row)
    if len(cells) != EXPECTED["cells"]:
        raise SystemExit(f"expected {EXPECTED['cells']} cells for selection, found {len(cells)}")

    for (family, method), members in sorted(cells.items()):
        if len(members) < per_cell:
            raise SystemExit(
                f"cell {family}|{method} holds {len(members)} predictions, "
                f"fewer than the {per_cell} requested per cell"
            )
        picks = []
        by_confidence = sorted(members, key=lambda r: r["plddt"])
        picks.append(("lowest_plddt", by_confidence[0]))
        picks.append(("highest_plddt", by_confidence[-1]))
        picks.append(("longest", max(members, key=lambda r: r["length"])))
        picks.append(("plddt_threshold", min(members, key=lambda r: abs(r["plddt"] - PLDDT_THRESHOLD))))
        scored = [r for r in members if r["tm"] is not None]
        if scored:
            picks.append(("tm_threshold", min(scored, key=lambda r: abs(r["tm"] - TM_THRESHOLD))))
        for row in sorted(members, key=lambda r: int(r["index"])):
            picks.append(("file_order", row))

        kept = 0
        for reason, row in picks:
            if kept >= per_cell:
                break
            if row["file"] in chosen:
                continue
            row = dict(row)
            row["selection_reason"] = reason
            chosen[row["file"]] = row
            kept += 1
        if kept != per_cell:
            raise SystemExit(f"cell {family}|{method} yielded {kept} selections, expected {per_cell}")

    return list(chosen.values())


def write_manifest(rows, path):
    """Write the manifest that fold.py consumes, carrying the archive keys through.

    expected_clean_sha256 lets fold.py verify, at the folding boundary, that the sequence it
    is about to fold is the one the archive recorded. The archived sequence is already clean,
    so this digest equals archive_sequence_sha256; it is written under its own name because
    fold.py checks it against the cleaned sequence for any manifest, archived or not.
    """
    fieldnames = [
        "record_id", "sequence", "expected_clean_sha256", "family", "method", "archive_index",
        "sa_chain", "archive_pdb", "reference", "archive_plddt_all_atom",
        "archive_tm_whole_chain", "archive_sequence_sha256", "selection_reason",
    ]
    ordered = sorted(rows, key=lambda r: (r["family"], r["method"], int(r["index"])))
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in ordered:
            clean, _ = clean_sequence(row["sequence"])
            writer.writerow({
                "record_id": f"{row['family']}|{row['method']}|{row['index']}",
                "sequence": row["sequence"],
                "expected_clean_sha256": sha256_text(clean),
                "family": row["family"],
                "method": row["method"],
                "archive_index": row["index"],
                "sa_chain": row["sa_chain"],
                "archive_pdb": row["file"],
                "reference": row["reference"],
                "archive_plddt_all_atom": row["plddt_all_atoms"],
                "archive_tm_whole_chain": row["tm_whole_chain"],
                "archive_sequence_sha256": row["sequence_sha256"],
                "selection_reason": row["selection_reason"],
            })
    return ordered


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["smoke", "gateb"], default="gateb")
    parser.add_argument("--out", required=True)
    parser.add_argument(
        "--per-cell",
        type=int,
        default=5,
        dest="per_cell",
        help="predictions per family and condition for the gateb sample",
    )
    args = parser.parse_args()

    rows, problems = annotate(read_observations())
    check_inventory(rows, problems)

    if args.mode == "smoke":
        shortest = dict(min(rows, key=lambda r: r["length"]))
        shortest["selection_reason"] = "shortest_archived"
        selected = [shortest]
    else:
        selected = select_gateb(rows, args.per_cell)

    written = write_manifest(selected, args.out)
    lengths = [r["length"] for r in written]
    print(
        f"wrote {len(written)} rows to {args.out}\n"
        f"  families {len({r['family'] for r in written})}, "
        f"conditions {len({r['method'] for r in written})}, "
        f"cells {len({(r['family'], r['method']) for r in written})}\n"
        f"  length {min(lengths)}-{max(lengths)}, "
        f"distinct sequences {len({r['sequence'] for r in written})}"
    )


if __name__ == "__main__":
    main()

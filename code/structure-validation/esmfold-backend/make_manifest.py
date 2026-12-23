"""Build a folding manifest from the archived ESMFold predictions.

The archived observation table records a SHA-256 of each predicted sequence but not the
sequence itself, so the inputs are reconstructed here from the alpha-carbon records of the
archived PDB files. Each archived prediction contains exactly the residues that were sent to
the retired API, which is what a paired comparison needs.

Two modes are available. `--mode smoke` emits the shortest archived prediction in one
family, for a first check that the backend runs at all. `--mode gateb` emits the stratified
paired sample that the backend equivalence test needs: every family, every condition, the
confidence extremes, the cases closest to the reporting thresholds, and the longest inputs.

Usage:
    .venv/bin/python make_manifest.py --mode gateb --out gateb_inputs.csv
"""

import argparse
import collections
import csv
import os

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
OBSERVATIONS = os.path.join(
    REPO_ROOT, "reviews", "evidence-audit", "data", "historical_observations.csv"
)

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

# The reporting thresholds used in the submitted manuscript. Predictions near either value
# are included deliberately, because a small backend shift there can move a reported count.
PLDDT_THRESHOLD = 70.0
TM_THRESHOLD = 0.5


def sequence_from_pdb(path):
    """Return the one-letter sequence of a predicted structure from its CA records.

    ESMFold writes one chain with contiguous residue numbering, so reading the alpha carbons
    in file order recovers the input sequence exactly.
    """
    residues = []
    with open(path) as handle:
        for line in handle:
            if not line.startswith("ATOM") or len(line) < 60:
                continue
            if line[12:16].strip() != "CA":
                continue
            residues.append(THREE_TO_ONE.get(line[17:20].strip(), "X"))
    return "".join(residues)


def read_observations():
    """Read the archived ESMFold observations, skipping the AlphaFold2 rows."""
    with open(OBSERVATIONS, newline="") as handle:
        rows = [r for r in csv.DictReader(handle) if r["predictor"] == "ESMFold"]
    if not rows:
        raise SystemExit("no ESMFold rows found in the archived observation table")
    return rows


def annotate(rows):
    """Attach the reconstructed sequence and numeric scores to each archived row."""
    annotated = []
    for row in rows:
        path = os.path.join(REPO_ROOT, row["file"])
        if not os.path.exists(path):
            continue
        sequence = sequence_from_pdb(path)
        if not sequence:
            continue
        row = dict(row)
        row["sequence"] = sequence
        row["length"] = len(sequence)
        row["plddt"] = float(row["plddt_all_atoms"])
        row["tm"] = float(row["tm_whole_chain"]) if row["tm_whole_chain"] else None
        annotated.append(row)
    return annotated


def select_gateb(rows, per_cell):
    """Choose a stratified paired sample across families, conditions and hard cases.

    Within each family and condition the selection takes the lowest and highest confidence
    prediction, the longest input, and the predictions closest to each reporting threshold,
    then fills the remainder in file order. Deliberately sampling the extremes limits what
    the result says about the population, which is why the backend check is an engineering
    test rather than a substitute for reassessing the manuscript's claims.
    """
    chosen = {}
    cells = collections.defaultdict(list)
    for row in rows:
        cells[(row["family"], row["method"])].append(row)

    for (family, method), members in sorted(cells.items()):
        picks = []
        by_confidence = sorted(members, key=lambda r: r["plddt"])
        picks.append(("lowest_plddt", by_confidence[0]))
        picks.append(("highest_plddt", by_confidence[-1]))
        picks.append(("longest", max(members, key=lambda r: r["length"])))
        picks.append((
            "plddt_threshold",
            min(members, key=lambda r: abs(r["plddt"] - PLDDT_THRESHOLD)),
        ))
        scored = [r for r in members if r["tm"] is not None]
        if scored:
            picks.append((
                "tm_threshold",
                min(scored, key=lambda r: abs(r["tm"] - TM_THRESHOLD)),
            ))
        for row in sorted(members, key=lambda r: int(r["index"])):
            picks.append(("file_order", row))

        kept = 0
        for reason, row in picks:
            if kept >= per_cell:
                break
            key = row["file"]
            if key in chosen:
                continue
            row = dict(row)
            row["selection_reason"] = reason
            chosen[key] = row
            kept += 1

    return list(chosen.values())


def write_manifest(rows, path):
    """Write the manifest that fold.py consumes, carrying the archive keys through."""
    fieldnames = [
        "record_id", "sequence", "family", "method", "archive_index", "sa_chain",
        "archive_pdb", "reference", "archive_plddt_all_atom", "archive_tm_whole_chain",
        "archive_sequence_sha256", "selection_reason",
    ]
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({
                "record_id": f"{row['family']}|{row['method']}|{row['index']}",
                "sequence": row["sequence"],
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

    rows = annotate(read_observations())
    print(f"archived ESMFold predictions available: {len(rows)}")

    if args.mode == "smoke":
        shortest = min(rows, key=lambda r: r["length"])
        shortest = dict(shortest)
        shortest["selection_reason"] = "shortest_archived"
        selected = [shortest]
    else:
        selected = select_gateb(rows, args.per_cell)

    write_manifest(selected, args.out)
    lengths = [len(r["sequence"]) for r in selected]
    print(
        f"wrote {len(selected)} rows to {args.out}\n"
        f"  families {len({r['family'] for r in selected})}, "
        f"conditions {len({r['method'] for r in selected})}\n"
        f"  length {min(lengths)}-{max(lengths)}, "
        f"distinct sequences {len({r['sequence'] for r in selected})}"
    )


if __name__ == "__main__":
    main()

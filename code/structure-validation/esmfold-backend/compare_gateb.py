"""Gate B: compare local ESMFold predictions against the archived API predictions.

For every prediction in the run, this script compares the new structure with the archived
one in three ways: directly, by superposing the two predicted structures on each other; by
confidence, using both the all-atom convention of the historical analysis and the
alpha-carbon convention used by consensus_plddt_regression.py; and by score, rescoring both
against the same reference file under the historical whole-chain normalization.

The direct structural comparison is the important one. Two different structures can receive
nearly identical scores against a third reference, so agreement on reference TM-score alone
does not establish that the backend produces the same structures.

The tolerances below were preregistered as engineering acceptance thresholds. They are not
established ESMFold equivalence standards, and passing them does not establish that the
manuscript's family-level conclusions are preserved. With roughly five observations per
family and condition, and with the extremes deliberately oversampled, this sample cannot
support population inference. It answers whether the backend is a usable replacement.

Usage:
    .venv/bin/python compare_gateb.py --run predictions/esmfold_v1_<digest>
"""

import argparse
import csv
import os
import re
import statistics
import subprocess
import sys

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
TMALIGN = os.path.join(REPO_ROOT, "code", "structure-validation", "bin", "TMalign")

# Preregistered acceptance thresholds. pLDDT values are in points on the 0-100 scale.
TOLERANCES = {
    "median_abs_plddt_diff": 0.5,
    "p95_abs_plddt_diff": 2.0,
    "median_abs_tm_diff": 0.002,
    "p95_abs_tm_diff": 0.01,
    "min_fraction_structure_tm_above": (0.99, 0.95),
}


def parse_bfactors(path):
    """Return all-atom and alpha-carbon B-factors, rescaled to the 0-100 pLDDT range.

    Both the archived API files and the Transformers backend write B-factors on the 0-1
    scale. extract_mean_plddt in run_structure_validation.jl rescales by 100 when the mean
    falls below 1.5, and the same rule is applied here so the two agree by construction.
    """
    all_atoms, alpha_carbons = [], []
    with open(path) as handle:
        for line in handle:
            if not line.startswith("ATOM") or len(line) < 66:
                continue
            try:
                value = float(line[60:66].strip())
            except ValueError:
                continue
            all_atoms.append(value)
            if line[12:16].strip() == "CA":
                alpha_carbons.append(value)
    scale = 100.0 if all_atoms and statistics.fmean(all_atoms) < 1.5 else 1.0
    return [v * scale for v in all_atoms], [v * scale for v in alpha_carbons]


def tmalign(query, reference):
    """Run the bundled TM-align and return its scores under both normalizations.

    The argument order and the default five-decimal output match the historical run. The
    compact -outfmt 2 output rounds to four decimals, which is enough to fail an exact
    replay for no substantive reason, so it is not used.
    """
    result = subprocess.run(
        [TMALIGN, query, reference], capture_output=True, text=True, check=False
    )
    if result.returncode != 0:
        return None
    scores = {}
    for line in result.stdout.split("\n"):
        if line.startswith("TM-score="):
            match = re.search(r"TM-score=\s*([\d.]+)", line)
            if not match:
                continue
            if "Chain_1" in line:
                scores["query_normalized"] = float(match.group(1))
            elif "Chain_2" in line:
                scores["reference_normalized"] = float(match.group(1))
        elif line.startswith("Aligned length"):
            match = re.search(r"RMSD=\s*([\d.]+)", line)
            if match:
                scores["rmsd"] = float(match.group(1))
            match = re.search(r"Aligned length=\s*(\d+)", line)
            if match:
                scores["aligned"] = int(match.group(1))
    return scores or None


def percentile(values, fraction):
    """Return the value at a fraction of the way through the sorted list."""
    if not values:
        return None
    ordered = sorted(values)
    index = min(int(round(fraction * (len(ordered) - 1))), len(ordered) - 1)
    return ordered[index]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", required=True, help="prediction run directory")
    parser.add_argument("--out", default=None, help="comparison CSV (default: in the run)")
    args = parser.parse_args()

    if not os.path.exists(TMALIGN):
        raise SystemExit(f"TM-align not found at {TMALIGN}")

    with open(os.path.join(args.run, "observations.csv"), newline="") as handle:
        observations = list(csv.DictReader(handle))

    rows = []
    for record in observations:
        if record["status"] != "ok":
            rows.append({**record, "comparison_status": record["status"]})
            continue

        new_pdb = os.path.join(args.run, record["pdb_file"])
        old_pdb = os.path.join(REPO_ROOT, record["archive_pdb"])
        reference = os.path.join(REPO_ROOT, record["reference"])

        row = {
            "record_id": record["record_id"],
            "family": record["family"],
            "method": record["method"],
            "selection_reason": record["selection_reason"],
            "clean_length": int(record["clean_length"]),
            "comparison_status": "ok",
        }

        if not os.path.exists(old_pdb):
            row["comparison_status"] = "archived prediction missing"
            rows.append(row)
            continue

        old_all, old_ca = parse_bfactors(old_pdb)
        new_all, new_ca = parse_bfactors(new_pdb)
        row["archived_plddt_all_atom"] = statistics.fmean(old_all) if old_all else None
        row["new_plddt_all_atom"] = statistics.fmean(new_all) if new_all else None
        row["archived_plddt_ca"] = statistics.fmean(old_ca) if old_ca else None
        row["new_plddt_ca"] = statistics.fmean(new_ca) if new_ca else None
        row["abs_plddt_diff_all_atom"] = abs(
            row["archived_plddt_all_atom"] - row["new_plddt_all_atom"]
        )
        row["abs_plddt_diff_ca"] = abs(row["archived_plddt_ca"] - row["new_plddt_ca"])
        row["atom_count_match"] = int(len(old_all) == len(new_all))

        direct = tmalign(old_pdb, new_pdb)
        row["structure_tm"] = direct["query_normalized"] if direct else None
        row["structure_rmsd"] = direct["rmsd"] if direct else None

        if os.path.exists(reference):
            old_scores = tmalign(old_pdb, reference)
            new_scores = tmalign(new_pdb, reference)
            if old_scores and new_scores:
                row["archived_tm_reference"] = old_scores["reference_normalized"]
                row["new_tm_reference"] = new_scores["reference_normalized"]
                row["abs_tm_diff"] = abs(
                    row["archived_tm_reference"] - row["new_tm_reference"]
                )
                # The archived table is the authority on the historical value. A mismatch
                # here means the replay itself is wrong, not that the backend differs.
                if record["archive_tm_whole_chain"]:
                    row["replay_delta"] = abs(
                        row["archived_tm_reference"]
                        - float(record["archive_tm_whole_chain"])
                    )
        rows.append(row)
        print(
            f"{row['record_id']:<34} L={row['clean_length']:<4} "
            f"structTM={row.get('structure_tm') or float('nan'):.5f} "
            f"dpLDDT={row.get('abs_plddt_diff_all_atom') or float('nan'):.3f} "
            f"dTM={row.get('abs_tm_diff') or float('nan'):.5f}",
            flush=True,
        )

    out_path = args.out or os.path.join(args.run, "gateb_comparison.csv")
    fieldnames = sorted({key for row in rows for key in row})
    with open(out_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    scored = [r for r in rows if r.get("structure_tm") is not None]
    plddt_diffs = [r["abs_plddt_diff_all_atom"] for r in scored]
    tm_diffs = [r["abs_tm_diff"] for r in scored if r.get("abs_tm_diff") is not None]
    structure_tms = [r["structure_tm"] for r in scored]
    replay = [r["replay_delta"] for r in scored if r.get("replay_delta") is not None]

    threshold, required = TOLERANCES["min_fraction_structure_tm_above"]
    above = sum(1 for v in structure_tms if v >= threshold) / len(structure_tms)

    checks = [
        ("median |pLDDT diff| (points)", statistics.median(plddt_diffs),
         TOLERANCES["median_abs_plddt_diff"]),
        ("95th pct |pLDDT diff| (points)", percentile(plddt_diffs, 0.95),
         TOLERANCES["p95_abs_plddt_diff"]),
        ("median |reference TM diff|", statistics.median(tm_diffs),
         TOLERANCES["median_abs_tm_diff"]),
        ("95th pct |reference TM diff|", percentile(tm_diffs, 0.95),
         TOLERANCES["p95_abs_tm_diff"]),
    ]

    print(f"\n{'=' * 72}\nGate B: {len(scored)} paired comparisons\n{'=' * 72}")
    failures = 0
    for label, value, limit in checks:
        ok = value <= limit
        failures += not ok
        print(f"  {'PASS' if ok else 'FAIL'}  {label:<34} {value:.5f}  (limit {limit})")
    ok = above >= required
    failures += not ok
    print(
        f"  {'PASS' if ok else 'FAIL'}  {'fraction structure TM >= ' + str(threshold):<34} "
        f"{above:.4f}  (limit {required})"
    )
    malformed = sum(1 for r in rows if r.get("comparison_status") != "ok")
    print(f"  {'PASS' if not malformed else 'FAIL'}  {'malformed or missing':<34} {malformed}")
    failures += bool(malformed)
    mismatched = sum(1 for r in scored if not r.get("atom_count_match", 1))
    print(f"  {'PASS' if not mismatched else 'FAIL'}  {'atom count mismatches':<34} {mismatched}")
    failures += bool(mismatched)

    if replay:
        print(
            f"\n  replay of archived scores: max deviation from the archived table "
            f"{max(replay):.2e}"
        )
    print(f"\n  structure TM: min {min(structure_tms):.5f}, median "
          f"{statistics.median(structure_tms):.5f}")
    print(f"  written to {out_path}")
    print(f"\n{'GATE B PASSED' if not failures else f'GATE B FAILED ({failures} criteria)'}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())

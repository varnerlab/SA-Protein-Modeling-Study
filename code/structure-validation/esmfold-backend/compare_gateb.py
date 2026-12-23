"""Gate B: compare local ESMFold predictions against the archived API predictions.

For every prediction in the run, this script compares the new structure with the archived one
in three ways: directly, by superposing the two predicted structures on each other; by
confidence, under both the all-atom convention of the historical analysis and the alpha-carbon
convention used by consensus_plddt_regression.py; and by score, rescoring both against the
same reference file under the historical whole-chain normalization.

The direct structural comparison is the important one. Two different structures can receive
nearly identical scores against a third reference, so agreement on reference TM-score alone
does not establish that the backend produces the same structures.

Acceptance is computed only after reconciliation. Every observation the run requested must
have a complete set of comparisons, and every replay of an archived score must reproduce the
archived table. An earlier version dropped a failed comparison from the statistics while still
reporting zero missing comparisons, so three failures among the disagreeing observations moved
the result from fail to pass. Missing data can no longer raise the agreement fraction, because
any missing comparison prevents the statistics from being computed at all.

This is an engineering test of one backend against another. It is not the manuscript's scoring
protocol: score.py and summarize.py measure confidence over alpha carbons and score against
reviewed observed domains rather than whole chains, and those choices move far more
classifications on this panel than the backend does. Do not use this script's output as a
revised manuscript measurement.

Usage:
    .venv/bin/python compare_gateb.py --run predictions/runs/<run_id>
"""

import argparse
import csv
import json
import math
import os
import re
import statistics
import subprocess
import sys

import validate
from validate import PdbError

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
TMALIGN = os.path.join(REPO_ROOT, "code", "structure-validation", "bin", "TMalign")

# Preregistered acceptance thresholds. Confidence is in points on the 0-100 scale throughout.
TOLERANCES = {
    "median_abs_plddt_diff": 0.5,
    "p95_abs_plddt_diff": 2.0,
    "median_abs_tm_diff": 0.002,
    "p95_abs_tm_diff": 0.01,
    "min_fraction_structure_tm_above": (0.99, 0.95),
    # The archived table is the authority on each historical value. A deviation here means
    # the replay is wrong, not that the backend differs, so it blocks acceptance.
    "max_replay_delta": 1e-5,
    "max_archived_plddt_delta_points": 1e-6,
}

# The manuscript's reporting thresholds, recorded separately for each confidence convention.
PLDDT_THRESHOLD_POINTS = 70.0
TM_THRESHOLD = 0.5

MEASUREMENTS = (
    "archived_plddt_all_atom_points",
    "new_plddt_all_atom_points",
    "archived_plddt_ca_points",
    "new_plddt_ca_points",
    "abs_plddt_diff_all_atom",
    "abs_plddt_diff_ca",
    "structure_tm",
    "structure_rmsd",
    "archived_tm_reference",
    "new_tm_reference",
    "abs_tm_diff",
    "replay_delta",
)


class TmAlignError(Exception):
    """Raised when TM-align fails or its output cannot be read with certainty."""


def tmalign(query, reference):
    """Run the bundled TM-align and return both normalizations and the chain lengths.

    The argument order and the default five-decimal output match the historical run. The
    compact -outfmt 2 output rounds to four decimals, which is enough to fail an exact replay
    for no substantive reason, so it is not used.

    Every field this function promises is required to be present and in range. Returning None
    on failure, as the previous version did, let a failed comparison leave the statistics
    without being counted anywhere.
    """
    for path in (query, reference):
        if not os.path.exists(path):
            raise TmAlignError(f"input missing: {path}")
    result = subprocess.run(
        [TMALIGN, query, reference], capture_output=True, text=True, check=False
    )
    if result.returncode != 0:
        raise TmAlignError(
            f"TM-align exited {result.returncode} for {os.path.basename(query)} vs "
            f"{os.path.basename(reference)}: {result.stderr.strip()[:200]}"
        )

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
            rmsd = re.search(r"RMSD=\s*([\d.]+)", line)
            aligned = re.search(r"Aligned length=\s*(\d+)", line)
            if rmsd:
                scores["rmsd"] = float(rmsd.group(1))
            if aligned:
                scores["aligned"] = int(aligned.group(1))

    lengths = re.findall(r"Length of Chain_[12]:\s*(\d+)", result.stdout)
    if len(lengths) != 2:
        raise TmAlignError(f"expected two chain lengths, found {lengths}")
    scores["query_length"] = int(lengths[0])
    scores["reference_length"] = int(lengths[1])

    for key in ("query_normalized", "reference_normalized", "rmsd", "aligned"):
        if key not in scores:
            raise TmAlignError(f"TM-align output is missing {key}")
    for key in ("query_normalized", "reference_normalized"):
        if not 0.0 <= scores[key] <= 1.0:
            raise TmAlignError(f"{key} is {scores[key]}, outside 0-1")
    return scores


def percentile(values, fraction):
    """Return a linearly interpolated quantile, matching the established protocol.

    The previous version rounded to the nearest ordered observation, which reported the
    all-atom 95th percentile as 0.246073 where interpolation gives 0.253092.
    """
    if not values:
        return None
    ordered = sorted(values)
    if len(ordered) == 1:
        return ordered[0]
    position = fraction * (len(ordered) - 1)
    low, high = math.floor(position), math.ceil(position)
    if low == high:
        return ordered[low]
    return ordered[low] + (position - low) * (ordered[high] - ordered[low])


def load_run(run_dir):
    """Read a finished run, refusing one that has no completion marker."""
    complete = os.path.join(run_dir, "COMPLETE")
    if not os.path.exists(complete):
        raise SystemExit(
            f"{run_dir} has no COMPLETE marker, so the run either failed or is still "
            f"going; comparing a partial run would measure whichever rows happened to finish"
        )
    with open(os.path.join(run_dir, "provenance.json")) as handle:
        provenance = json.load(handle)
    with open(os.path.join(run_dir, "observations.csv"), newline="") as handle:
        observations = list(csv.DictReader(handle))
    with open(complete) as handle:
        marker = json.load(handle)

    if marker["manifest_sha256"] != provenance["manifest_sha256"]:
        raise SystemExit(f"{run_dir}: the completion marker and provenance name different manifests")
    if marker["observations"] != len(observations):
        raise SystemExit(
            f"{run_dir}: the marker records {marker['observations']} observations but the "
            f"table holds {len(observations)}"
        )
    return provenance, observations


def compare_one(record):
    """Compare one observation and return its row. Raises on anything incomplete."""
    new_pdb = os.path.join(REPO_ROOT, record["pdb_file"])
    old_pdb = os.path.join(REPO_ROOT, record["archive_pdb"])
    reference = os.path.join(REPO_ROOT, record["reference"])

    row = {
        "record_id": record["record_id"],
        "family": record["family"],
        "method": record["method"],
        "selection_reason": record["selection_reason"],
        "clean_length": int(record["clean_length"]),
        "archived_sequence_key": record["archive_sequence_sha256"],
        "comparison_status": "ok",
    }

    # Both structures are re-read and re-validated here. The run's own table is not taken as
    # evidence that the file on disk is still the structure it describes.
    old = validate.measure_file(old_pdb)
    expected = old["sequence"]
    if old["sequence_sha256"] != record["archive_sequence_sha256"]:
        raise PdbError(f"{old_pdb}: archived file no longer matches its recorded digest")
    new = validate.inspect_file(new_pdb, expected)

    row["archived_plddt_all_atom_points"] = old["mean_plddt_all_atom_points"]
    row["new_plddt_all_atom_points"] = new["mean_plddt_all_atom_points"]
    row["archived_plddt_ca_points"] = old["mean_plddt_ca_points"]
    row["new_plddt_ca_points"] = new["mean_plddt_ca_points"]
    row["abs_plddt_diff_all_atom"] = abs(
        old["mean_plddt_all_atom_points"] - new["mean_plddt_all_atom_points"]
    )
    row["abs_plddt_diff_ca"] = abs(old["mean_plddt_ca_points"] - new["mean_plddt_ca_points"])
    row["atom_count_match"] = int(old["n_atom_records"] == new["n_atom_records"])
    row["archived_plddt_delta_points"] = abs(
        old["mean_plddt_all_atom_points"] - float(record["archive_plddt_all_atom"])
    )

    direct = tmalign(old_pdb, new_pdb)
    if not direct["query_length"] == direct["reference_length"] == len(expected):
        raise TmAlignError(
            f"{record['record_id']}: direct alignment chain lengths "
            f"{direct['query_length']} and {direct['reference_length']} do not both equal "
            f"{len(expected)}"
        )
    row["structure_tm"] = direct["query_normalized"]
    row["structure_rmsd"] = direct["rmsd"]
    row["structure_aligned"] = direct["aligned"]

    old_scores = tmalign(old_pdb, reference)
    new_scores = tmalign(new_pdb, reference)
    if old_scores["reference_length"] != new_scores["reference_length"]:
        raise TmAlignError(f"{record['record_id']}: the reference changed length between alignments")
    row["archived_tm_reference"] = old_scores["reference_normalized"]
    row["new_tm_reference"] = new_scores["reference_normalized"]
    row["abs_tm_diff"] = abs(row["archived_tm_reference"] - row["new_tm_reference"])
    row["replay_delta"] = abs(
        row["archived_tm_reference"] - float(record["archive_tm_whole_chain"])
    )

    row["crossing_plddt_all_atom"] = int(
        (row["new_plddt_all_atom_points"] > PLDDT_THRESHOLD_POINTS)
        != (row["archived_plddt_all_atom_points"] > PLDDT_THRESHOLD_POINTS)
    )
    row["crossing_plddt_ca"] = int(
        (row["new_plddt_ca_points"] > PLDDT_THRESHOLD_POINTS)
        != (row["archived_plddt_ca_points"] > PLDDT_THRESHOLD_POINTS)
    )
    row["crossing_tm_reference"] = int(
        (row["new_tm_reference"] > TM_THRESHOLD) != (row["archived_tm_reference"] > TM_THRESHOLD)
    )
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", required=True, help="finished prediction run directory")
    parser.add_argument("--out", default=None, help="comparison CSV (default: in the run)")
    args = parser.parse_args()

    if not os.path.exists(TMALIGN):
        raise SystemExit(f"TM-align not found at {TMALIGN}")

    provenance, observations = load_run(args.run)
    print(
        f"run {provenance['run_id']}, backend {provenance['config_digest']}, "
        f"{len(observations)} observations",
        flush=True,
    )

    rows, failures = [], []
    for record in observations:
        if record["status"] != "ok":
            failures.append(f"{record['record_id']}: run status {record['status']}")
            rows.append({
                "record_id": record["record_id"],
                "comparison_status": f"run status {record['status']}",
            })
            continue
        try:
            row = compare_one(record)
        except (PdbError, TmAlignError, OSError, ValueError) as error:
            failures.append(f"{record['record_id']}: {type(error).__name__}: {error}")
            rows.append({
                "record_id": record["record_id"],
                "comparison_status": f"{type(error).__name__}: {error}",
            })
            continue
        rows.append(row)
        print(
            f"{row['record_id']:<34} L={row['clean_length']:<4} "
            f"structTM={row['structure_tm']:.5f} "
            f"dpLDDT={row['abs_plddt_diff_all_atom']:.3f} "
            f"dTM={row['abs_tm_diff']:.5f}",
            flush=True,
        )

    out_path = args.out or os.path.join(args.run, "gateb_comparison.csv")
    fieldnames = sorted({key for row in rows for key in row})
    with open(out_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    print(f"\nwritten to {out_path}")

    # Reconciliation comes before any statistic. A comparison that did not happen cannot be
    # allowed to shrink a denominator.
    missing = [
        f"{r['record_id']}: {key} absent"
        for r in rows
        if r.get("comparison_status") == "ok"
        for key in MEASUREMENTS
        if r.get(key) is None
    ]
    expected_rows = provenance["requested_rows"] if provenance["limit"] is None else len(observations)
    if len(rows) != expected_rows:
        failures.append(f"compared {len(rows)} rows against {expected_rows} requested")

    print(f"\n{'=' * 72}\nGate B reconciliation\n{'=' * 72}")
    print(f"  requested observations            {expected_rows}")
    print(f"  complete comparisons              {sum(1 for r in rows if r.get('comparison_status') == 'ok')}")
    print(f"  failed or incomplete comparisons  {len(failures) + len(missing)}")
    if failures or missing:
        for line in (failures + missing)[:20]:
            print(f"    {line}")

        # The controls protocol asks a partial panel to be classified rather than only
        # refused: a partial run is inconclusive unless even perfect remaining comparisons
        # could no longer meet a tolerance, which is a definitive failure.
        usable = [r for r in rows if r.get("comparison_status") == "ok" and r.get("structure_tm") is not None]
        threshold, required = TOLERANCES["min_fraction_structure_tm_above"]
        passing = sum(1 for r in usable if r["structure_tm"] >= threshold)
        outstanding = expected_rows - len(usable)
        best_possible = (passing + outstanding) / expected_rows if expected_rows else 0.0
        definitive = best_possible < required
        print(
            f"\n  best possible agreement if every outstanding comparison succeeded: "
            f"{best_possible:.4f} against the {required} limit"
        )
        print(
            f"\nGATE B {'DEFINITIVELY FAILED' if definitive else 'INCONCLUSIVE'}: "
            f"{len(failures) + len(missing)} comparisons are missing or incomplete, so "
            f"acceptance statistics are not computed from a partial panel."
            + ("" if definitive else " Perfect remaining comparisons could still meet the limit.")
        )
        return 1 if definitive else 2

    scored = [r for r in rows if r["comparison_status"] == "ok"]
    plddt_diffs = [r["abs_plddt_diff_all_atom"] for r in scored]
    tm_diffs = [r["abs_tm_diff"] for r in scored]
    structure_tms = [r["structure_tm"] for r in scored]

    threshold, required = TOLERANCES["min_fraction_structure_tm_above"]
    checks = [
        ("median |pLDDT diff| (points)", statistics.median(plddt_diffs),
         TOLERANCES["median_abs_plddt_diff"]),
        ("95th pct |pLDDT diff| (points)", percentile(plddt_diffs, 0.95),
         TOLERANCES["p95_abs_plddt_diff"]),
        ("median |reference TM diff|", statistics.median(tm_diffs),
         TOLERANCES["median_abs_tm_diff"]),
        ("95th pct |reference TM diff|", percentile(tm_diffs, 0.95),
         TOLERANCES["p95_abs_tm_diff"]),
        ("max archived score replay delta", max(r["replay_delta"] for r in scored),
         TOLERANCES["max_replay_delta"]),
        ("max archived confidence delta", max(r["archived_plddt_delta_points"] for r in scored),
         TOLERANCES["max_archived_plddt_delta_points"]),
    ]

    print(f"\n{'=' * 72}\nGate B: {len(scored)} paired comparisons\n{'=' * 72}")
    failed_criteria = 0
    for label, value, limit in checks:
        ok = value <= limit
        failed_criteria += not ok
        print(f"  {'PASS' if ok else 'FAIL'}  {label:<34} {value:.5g}  (limit {limit})")

    above = sum(1 for v in structure_tms if v >= threshold) / len(structure_tms)
    ok = above >= required
    failed_criteria += not ok
    print(
        f"  {'PASS' if ok else 'FAIL'}  {'fraction structure TM >= ' + str(threshold):<34} "
        f"{above:.4f}  (limit {required})"
    )

    mismatched = sum(1 for r in scored if not r["atom_count_match"])
    failed_criteria += bool(mismatched)
    print(f"  {'PASS' if not mismatched else 'FAIL'}  {'atom count mismatches':<34} {mismatched}")

    # Reported for both conventions rather than gated. A crossing is information the revised
    # manuscript needs, not a defect in the backend.
    print(
        f"\n  threshold crossings: all-atom confidence "
        f"{sum(r['crossing_plddt_all_atom'] for r in scored)}, "
        f"alpha-carbon confidence {sum(r['crossing_plddt_ca'] for r in scored)}, "
        f"reference TM {sum(r['crossing_tm_reference'] for r in scored)}"
    )
    for r in scored:
        if r["crossing_plddt_all_atom"] or r["crossing_plddt_ca"] or r["crossing_tm_reference"]:
            print(
                f"    {r['record_id']}: all-atom {r['archived_plddt_all_atom_points']:.3f} to "
                f"{r['new_plddt_all_atom_points']:.3f}, CA "
                f"{r['archived_plddt_ca_points']:.3f} to {r['new_plddt_ca_points']:.3f}, "
                f"refTM {r['archived_tm_reference']:.5f} to {r['new_tm_reference']:.5f}"
            )

    # Both denominators are reported. The earlier fixed-panel audit preregistered the same two
    # units, as planned_rows and unique_sensitivity in controls/backend_summary.csv, so this is
    # the established practice here rather than a second look after seeing the result.
    by_sequence = {}
    for r in scored:
        by_sequence.setdefault(r["archived_sequence_key"], r["structure_tm"])
    distinct_fraction = (
        sum(1 for v in by_sequence.values() if v >= threshold) / len(by_sequence)
    )
    print(
        f"\n  structure TM: min {min(structure_tms):.5f}, median "
        f"{statistics.median(structure_tms):.5f}\n"
        f"  agreement per observation: {above:.4f} ({len(structure_tms)} observations)\n"
        f"  agreement per distinct sequence: {distinct_fraction:.4f} "
        f"({len(by_sequence)} sequences)"
    )
    print(
        f"\n{'GATE B PASSED' if not failed_criteria else f'GATE B FAILED ({failed_criteria} criteria)'}"
    )
    return 1 if failed_criteria else 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Refresh the stale rows of the integrity lock, and measure what made them stale.

The lock at reviews/sequence-benchmark/integrity/checksums.csv was written at commit 67b3b0d.
Commit 4e2b60e regenerated ten audit outputs under reviews/evidence-audit when the Python
environment moved to NumPy 2.5.5, and the lock was not updated with them. Both intact.py and
integrity_check.py verify every row of the lock before doing anything else, so ten stale rows
stopped either check from running on a fresh checkout.

Two modes:

  --drift   Compare each listed file between the commit that wrote the lock and the commit that
            migrated it, cell by cell, and report the largest absolute and relative change. This
            is the evidence that the rows are stale rather than the files corrupt. It reads only
            git history and changes nothing.

  --write   Repair the audit manifest cross-reference, then refresh the lock. Only rows whose file is on the expected stale list are refreshed.
            The refresh aborts without writing if any other row mismatches, if a file on the
            stale list in fact matches, or if the refreshed count is not exactly the expected
            one. Run it with neither flag for a dry run that reports what it would change.

Refreshing the lock also requires updating the AUDIT constant in intact.py to the new lock
digest, which this script prints. benchmark_snapshot.py imports AUDIT from intact.py, so that
check follows the same value. reviews/sequence-benchmark/integrity/lock-refresh-2026-12-24.md
records the refresh this script was written to perform.
"""

import argparse
import csv
import hashlib
import io
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[3]
LOCK = ROOT / "reviews/sequence-benchmark/integrity/checksums.csv"

# The commit that wrote the lock, and the commit that regenerated the files it covers.
WROTE_LOCK = "67b3b0d"
MIGRATED = "4e2b60e"

# The seven audit manifests cross-reference one another's digests. The migration refreshed
# consensus/inputs.csv, which records consensus/replay/settings.csv, but did not refresh
# controls/control_inputs.csv, which records consensus/inputs.csv. That omission is repaired
# first, because repairing it changes control_inputs.csv and so changes the lock row for it.
# Each entry is the manifest to repair and the single row within it to refresh.
CROSSREF = (
    ("reviews/evidence-audit/controls/control_inputs.csv",
     "reviews/evidence-audit/consensus/inputs.csv"),
)

STALE = (
    "reviews/evidence-audit/consensus/inputs.csv",
    "reviews/evidence-audit/consensus/measures.csv",
    "reviews/evidence-audit/consensus/percentiles.csv",
    "reviews/evidence-audit/consensus/replay/settings.csv",
    "reviews/evidence-audit/consensus/summary.csv",
    "reviews/evidence-audit/consensus/uncertainty.csv",
    "reviews/evidence-audit/data/composition.csv",
    "reviews/evidence-audit/data/covariation.csv",
    "reviews/evidence-audit/data/identity.csv",
    "reviews/evidence-audit/data/scaling.csv",
    # Changed by the cross-reference repair above, not by the migration.
    "reviews/evidence-audit/controls/control_inputs.csv",
)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def at(rev, path):
    """Return a file's bytes as of a commit."""
    done = subprocess.run(["git", "-C", str(ROOT), "show", f"{rev}:{path}"],
                          capture_output=True, check=True)
    return done.stdout


def rows_of(data):
    reader = csv.DictReader(io.StringIO(data.decode()))
    rows = list(reader)
    if reader.fieldnames != ["file", "sha256"]:
        raise SystemExit(f"the lock's columns changed: {reader.fieldnames}")
    return rows


def drift():
    """Report how far the migrated files moved from the versions the lock recorded."""
    cells = differing = 0
    worst_abs = worst_rel = 0.0
    where_abs = where_rel = None
    textual = []
    for path in STALE:
        before = list(csv.reader(io.StringIO(at(WROTE_LOCK, path).decode())))
        after = list(csv.reader(io.StringIO(at(MIGRATED, path).decode())))
        if len(before) != len(after) or before[0] != after[0]:
            raise SystemExit(f"{path} changed shape across the migration, which this check "
                             f"does not cover: {len(before)} rows to {len(after)}")
        header = before[0]
        for index, (old, new) in enumerate(zip(before, after)):
            if len(old) != len(new):
                raise SystemExit(f"{path} row {index} changed width across the migration")
            for column, (a, b) in enumerate(zip(old, new)):
                cells += 1
                if a == b:
                    continue
                name = header[column] if index else f"column {column}"
                try:
                    x, y = float(a), float(b)
                except ValueError:
                    textual.append((path, name, a, b))
                    continue
                differing += 1
                gap = abs(x - y)
                scale = max(abs(x), abs(y))
                relative = gap / scale if scale > 0 else 0.0
                if gap > worst_abs:
                    worst_abs, where_abs = gap, (path, name, a, b)
                if relative > worst_rel:
                    worst_rel, where_rel = relative, (path, name, a, b)
    print(f"comparing {WROTE_LOCK} (wrote the lock) against {MIGRATED} (migrated the files)")
    print(f"  cells compared               {cells:>10,}")
    print(f"  cells differing numerically  {differing:>10,}   ({100 * differing / cells:.3f} per cent)")
    print(f"  largest absolute difference  {worst_abs:>10.3e}   {where_abs[0]} {where_abs[1]}")
    print(f"  largest relative difference  {worst_rel:>10.3e}   {where_rel[0]} {where_rel[1]}")
    print(f"  float64 epsilon              {sys.float_info.epsilon:>10.3e}   "
          f"worst relative is {worst_rel / sys.float_info.epsilon:,.0f} times epsilon")
    print(f"  non-numeric differences      {len(textual):>10,}")
    for path, name, a, b in textual:
        print(f"    {path} [{name}]  {a!r} -> {b!r}")


def crossref(write):
    """Refresh the one digest an audit manifest records for another audit manifest."""
    for manifest, target in CROSSREF:
        path = ROOT / manifest
        raw = path.read_bytes()
        reader = csv.DictReader(io.StringIO(raw.decode()))
        fields = reader.fieldnames
        rows = list(reader)
        actual = digest((ROOT / target).read_bytes())
        hits = [r for r in rows if r["file"] == target]
        if len(hits) != 1:
            raise SystemExit(f"{manifest} holds {len(hits)} rows for {target}, expected one. "
                             f"Refusing to write.")
        recorded = hits[0]["sha256"]
        if recorded == actual:
            print(f"{manifest}: the row for {target} is already current")
            continue
        for other in rows:
            if other is hits[0]:
                continue
            if digest((ROOT / other["file"]).read_bytes()) != other["sha256"]:
                raise SystemExit(f"{manifest} also records a stale digest for {other['file']}, "
                                 f"which this script does not cover. Refusing to write.")
        hits[0]["sha256"] = actual
        buffer = io.StringIO()
        writer = csv.DictWriter(buffer, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        updated = buffer.getvalue().encode()
        print(f"{manifest}: row for {target}")
        print(f"    {recorded} -> {actual}")
        print(f"  manifest digest was    {digest(raw)}")
        print(f"  manifest digest becomes {digest(updated)}")
        if write:
            path.write_bytes(updated)
            print("  written")


def refresh(write):
    """Refresh only the expected stale rows, or refuse to touch the lock at all."""
    raw = LOCK.read_bytes()
    if b"\r" in raw:
        raise SystemExit("the lock holds CRLF line endings, which this script would rewrite")
    rows = rows_of(raw)
    expected = set(STALE)
    touched = []
    for row in rows:
        current = digest((ROOT / row["file"]).read_bytes())
        if current == row["sha256"]:
            if row["file"] in expected:
                raise SystemExit(f"{row['file']} is listed stale but already matches the lock, "
                                 f"so this script is out of date. Refusing to write.")
            continue
        if row["file"] not in expected:
            raise SystemExit(f"{row['file']} does not match the lock and is not an expected "
                             f"stale row. Refusing to write: investigate this file first.")
        touched.append((row["file"], row["sha256"], current))
        row["sha256"] = current
    if len(touched) != len(expected):
        raise SystemExit(f"expected {len(expected)} stale rows, found {len(touched)}. "
                         f"Refusing to write.")
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=["file", "sha256"], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    updated = buffer.getvalue().encode()
    print(f"lock rows {len(rows)}, refreshed {len(touched)}, "
          f"left unchanged {len(rows) - len(touched)}")
    for path, old, new in touched:
        print(f"  {path}\n    {old} -> {new}")
    print(f"\nlock digest was    {digest(raw)}")
    print(f"lock digest becomes {digest(updated)}")
    if write:
        LOCK.write_bytes(updated)
        print(f"\nWritten. Set AUDIT in intact.py to {digest(updated)}")
    else:
        print("\nDry run. Pass --write to apply, then update AUDIT in intact.py.")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--drift", action="store_true",
                        help="Measure the content change that made the rows stale. Writes nothing.")
    parser.add_argument("--write", action="store_true",
                        help="Apply the refresh. Without it, the refresh is a dry run.")
    args = parser.parse_args()
    if args.drift:
        drift()
    else:
        crossref(args.write)
        print()
        refresh(args.write)


if __name__ == "__main__":
    main()

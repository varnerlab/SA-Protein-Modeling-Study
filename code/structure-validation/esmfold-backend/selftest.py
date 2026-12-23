"""Exercise the backend's refusal and recovery paths with deliberately broken inputs.

Reading the code establishes what it intends to do. This runs it against inputs that are
wrong in each way that matters and checks what it actually does. Every scenario here
corresponds to a defect found in review: a cache file that was accepted because its path
existed, a manifest whose rows had been silently reduced, a confidence column recorded on the
wrong scale, and a comparison that passed by losing observations.

Two tiers run. The input tier needs no model, because every input check happens before the
checkpoint is loaded. The folding tier loads the checkpoint once per invocation and folds a
few short sequences, so it takes a few minutes.

Usage:
    .venv/bin/python selftest.py --outdir /tmp/selftest            # both tiers
    .venv/bin/python selftest.py --outdir /tmp/selftest --inputs-only
"""

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys

import validate

HERE = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
ARCHIVE = os.path.join(REPO_ROOT, "reviews", "evidence-audit", "data", "historical_observations.csv")
PYTHON = sys.executable


class Report:
    """Collect scenario outcomes so every scenario runs even after one fails."""

    def __init__(self):
        self.results = []

    def check(self, scenario, passed, detail=""):
        self.results.append((scenario, passed, detail))
        print(f"  {'pass' if passed else 'FAIL'}  {scenario}" + (f"  [{detail}]" if detail else ""),
              flush=True)

    def summary(self):
        failed = [s for s, ok, _ in self.results if not ok]
        print(f"\n{len(self.results) - len(failed)}/{len(self.results)} scenarios behaved correctly")
        for scenario in failed:
            print(f"  FAILED: {scenario}")
        return 1 if failed else 0


def short_archive_rows(count):
    """Return the shortest distinct archived predictions, with their reconstructed sequences."""
    with open(ARCHIVE, newline="") as handle:
        rows = [r for r in csv.DictReader(handle) if r["predictor"] == "ESMFold"]
    seen, out = set(), []
    for row in sorted(rows, key=lambda r: r["file"]):
        info = validate.measure_file(os.path.join(REPO_ROOT, row["file"]))
        if info["sequence_sha256"] in seen:
            continue
        seen.add(info["sequence_sha256"])
        out.append({**row, "sequence": info["sequence"], "length": info["n_residues"]})
    out.sort(key=lambda r: r["length"])
    return out[:count]


def write_manifest(path, records):
    """Write a manifest in the shape fold.py expects."""
    fieldnames = [
        "record_id", "sequence", "expected_clean_sha256", "family", "method", "archive_index",
        "sa_chain", "archive_pdb", "reference", "archive_plddt_all_atom",
        "archive_tm_whole_chain", "archive_sequence_sha256", "selection_reason",
    ]
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(records)


def manifest_row(row, record_id=None, sequence=None, expected=None):
    """Build one manifest row from an archived observation, with optional substitutions."""
    sequence = row["sequence"] if sequence is None else sequence
    return {
        "record_id": record_id or f"{row['family']}|{row['method']}|{row['index']}",
        "sequence": sequence,
        "expected_clean_sha256": expected if expected is not None else validate.sha256_text(sequence),
        "family": row["family"],
        "method": row["method"],
        "archive_index": row["index"],
        "sa_chain": row["sa_chain"],
        "archive_pdb": row["file"],
        "reference": row["reference"],
        "archive_plddt_all_atom": row["plddt_all_atoms"],
        "archive_tm_whole_chain": row["tm_whole_chain"],
        "archive_sequence_sha256": row["sequence_sha256"],
        "selection_reason": "selftest",
    }


def run_fold(manifest, outdir, extra=()):
    """Invoke fold.py and return its exit code and combined output."""
    command = [PYTHON, os.path.join(HERE, "fold.py"), "--manifest", manifest, "--outdir", outdir]
    result = subprocess.run(command + list(extra), capture_output=True, text=True, cwd=HERE)
    return result.returncode, result.stdout + result.stderr


def latest_run(outdir):
    """Return the most recent run directory under outdir."""
    runs = os.path.join(outdir, "runs")
    names = sorted(os.listdir(runs))
    return os.path.join(runs, names[-1])


def observations_of(run_dir):
    with open(os.path.join(run_dir, "observations.csv"), newline="") as handle:
        return list(csv.DictReader(handle))


def input_tier(report, workdir, rows):
    """Scenarios that must be refused before the checkpoint is loaded."""
    print("\ninput tier (no model required)")

    good = os.path.join(workdir, "good.csv")
    write_manifest(good, [manifest_row(r) for r in rows[:2]])

    cases = [
        (
            "repeated record_id is refused",
            [manifest_row(rows[0]), manifest_row(rows[1], record_id=f"{rows[0]['family']}|{rows[0]['method']}|{rows[0]['index']}")],
            (),
            "repeats",
        ),
        (
            "gap characters in a sequence stop preflight",
            [manifest_row(rows[0], sequence=rows[0]["sequence"][:5] + "---" + rows[0]["sequence"][5:])],
            (),
            "lost characters during cleaning",
        ),
        (
            "a sequence that cleans to nothing stops preflight",
            [manifest_row(rows[0], sequence="----", expected="")],
            (),
            "empty after cleaning",
        ),
        (
            "a wrong expected digest stops preflight",
            [manifest_row(rows[0], expected="0" * 64)],
            (),
            "does not match the manifest",
        ),
    ]
    for scenario, records, extra, needle in cases:
        path = os.path.join(workdir, scenario.replace(" ", "_")[:40] + ".csv")
        write_manifest(path, records)
        code, output = run_fold(path, os.path.join(workdir, "out"), extra)
        report.check(scenario, code != 0 and needle in output, f"exit {code}")

    code, output = run_fold(good, os.path.join(workdir, "out"), ("--expect-manifest-sha256", "0" * 64))
    report.check(
        "a manifest digest that does not match the frozen one is refused",
        code != 0 and "is not the frozen one" in output,
        f"exit {code}",
    )

    code, output = run_fold(
        good, os.path.join(workdir, "out"),
        ("--expect-manifest-sha256", validate.sha256_file(good), "--limit", "1"),
    )
    report.check(
        "a matching manifest digest is accepted",
        "does not match the expected" not in output,
        f"exit {code}",
    )
    return good


def folding_tier(report, workdir, rows, manifest):
    """Scenarios that fold, reuse and recover from a damaged cache."""
    print("\nfolding tier (loads the checkpoint)")
    outdir = os.path.join(workdir, "fold")

    # A manifest holding a repeated sequence under two identifiers, to check that multiplicity
    # is preserved while the work is done once.
    duplicated = os.path.join(workdir, "duplicated.csv")
    records = [manifest_row(rows[0]), manifest_row(rows[1]), manifest_row(rows[0], record_id="REPEAT|of|first")]
    write_manifest(duplicated, records)

    code, output = run_fold(duplicated, outdir)
    run_dir = latest_run(outdir)
    observations = observations_of(run_dir)
    sources = [o["source"] for o in observations]
    report.check(
        "a fresh run folds, validates and completes",
        code == 0 and os.path.exists(os.path.join(run_dir, "COMPLETE")),
        f"exit {code}, sources {sources}",
    )
    report.check(
        "a repeated sequence is folded once and recorded three times",
        len(observations) == 3 and sources.count("inference") == 2 and sources.count("memory_reuse") == 1,
        f"{sources}",
    )
    report.check(
        "reuse carries no inference time",
        all(float(o["inference_seconds"]) == 0.0 for o in observations if o["source"] != "inference"),
        "",
    )
    report.check(
        "confidence is recorded in points, not on the 0-1 scale",
        all(10.0 < float(o["mean_plddt_ca_points"]) <= 100.0 for o in observations),
        f"{[round(float(o['mean_plddt_ca_points']), 1) for o in observations]}",
    )

    cache_dir = os.path.join(outdir, "cache", sorted(os.listdir(os.path.join(outdir, "cache")))[0])
    target = os.path.join(cache_dir, observations[0]["clean_sha256"] + ".pdb")
    original = open(target).read()

    # A second run with an intact cache must reuse it and do no inference.
    code, output = run_fold(duplicated, outdir)
    second = observations_of(latest_run(outdir))
    report.check(
        "an intact cache is reused without refolding",
        code == 0 and sum(1 for o in second if o["source"] == "inference") == 0,
        f"sources {[o['source'] for o in second]}",
    )
    report.check(
        "a second run writes its own run directory",
        len(os.listdir(os.path.join(outdir, "runs"))) == 2,
        "",
    )

    corruptions = {
        "a truncated cache file is quarantined and refolded":
            "\n".join(l for l in original.split("\n") if l.startswith("ATOM"))[:200] + "\nEND\n",
        "an empty cache file is quarantined and refolded": "",
        "a cache file holding another protein is quarantined and refolded":
            open(os.path.join(REPO_ROOT, rows[1]["file"])).read(),
    }
    for scenario, payload in corruptions.items():
        with open(target, "w") as handle:
            handle.write(payload)
        code, output = run_fold(duplicated, outdir)
        current = observations_of(latest_run(outdir))
        match = [o for o in current if o["clean_sha256"] == observations[0]["clean_sha256"]]
        refolded = any(o["source"] == "inference" for o in match)
        quarantined = any(o["cache_quarantined"] == "1" for o in match)
        restored = open(target).read() == original
        report.check(
            scenario,
            code == 0 and refolded and quarantined and restored,
            f"exit {code}, refolded {refolded}, quarantined {quarantined}, byte-identical {restored}",
        )

    # The comparison must refuse a run that never completed.
    incomplete = latest_run(outdir)
    os.replace(os.path.join(incomplete, "COMPLETE"), os.path.join(incomplete, "COMPLETE.moved"))
    result = subprocess.run(
        [PYTHON, os.path.join(HERE, "compare_gateb.py"), "--run", incomplete],
        capture_output=True, text=True, cwd=HERE,
    )
    report.check(
        "the comparison refuses a run with no completion marker",
        result.returncode != 0 and "no COMPLETE marker" in (result.stdout + result.stderr),
        f"exit {result.returncode}",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", required=True, help="scratch directory; contents are replaced")
    parser.add_argument("--inputs-only", action="store_true", dest="inputs_only")
    args = parser.parse_args()

    workdir = os.path.abspath(args.outdir)
    if os.path.exists(workdir):
        shutil.rmtree(workdir)
    os.makedirs(workdir)

    rows = short_archive_rows(3)
    print(f"using archived predictions of {[r['length'] for r in rows]} residues")

    report = Report()
    manifest = input_tier(report, workdir, rows)
    if not args.inputs_only:
        folding_tier(report, workdir, rows, manifest)
    return report.summary()


if __name__ == "__main__":
    raise SystemExit(main())

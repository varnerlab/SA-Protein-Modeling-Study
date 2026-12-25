#!/usr/bin/env python3
"""Run the folding backend against deliberately wrong inputs and require it to refuse.

Every check here failed to refuse at some point during development, so each one is a
regression test for a defect that reached the tree, not a hypothetical. The panel this
backend is about to fold takes about 155 hours and there is no time to repeat it, so the
cases that matter are the ones where the backend would otherwise report success over the
wrong inputs.

The suite needs a cache to seed from, so that cases which must reach the folding loop finish
in seconds instead of minutes. Point --seed-cache at the pilot's cache directory.

Usage:
    .venv/bin/python test_safeguards.py \
        --panel ../../../reviews/sequence-benchmark/structure-inventory/review/main_ordered.csv \
        --seed-cache predictions/pilot/cache/esmfold_v1_9533d090d45e1432 \
        --workdir /tmp/safeguards
"""

import argparse
import csv
import glob
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
FOLD = os.path.join(HERE, "fold.py")
CONFIG_DIGEST = "9533d090d45e1432"


class Results:
    def __init__(self):
        self.passed = []
        self.failed = []

    def check(self, name, condition, detail=""):
        (self.passed if condition else self.failed).append(name)
        mark = "pass" if condition else "FAIL"
        print(f"  [{mark}] {name}" + (f"\n         {detail}" if detail and not condition else ""))

    def report(self):
        total = len(self.passed) + len(self.failed)
        print(f"\n{len(self.passed)} of {total} checks passed")
        for name in self.failed:
            print(f"  FAILED: {name}")
        return 1 if self.failed else 0


def fold(python, *arguments, timeout=1800):
    """Run the backend and return its exit status and combined output."""
    done = subprocess.run([python, FOLD, *arguments], capture_output=True, text=True,
                          timeout=timeout, cwd=HERE)
    return done.returncode, done.stdout + done.stderr


def marker_count(outdir, name):
    return len(glob.glob(os.path.join(outdir, "runs", "*", name)))


def write_rows(path, rows, fieldnames):
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def build_inputs(panel, seed, workdir):
    """Carve a small manifest out of the frozen panel, from rows the seed cache already holds.

    The rows must be present in the directory this suite seeds from, not merely cached
    somewhere. Drawing from any cache made the cases that reach the folding loop fold three
    three-hundred-residue sequences for real, which turned an eleven-second check into five
    minutes and told us nothing extra. The shortest rows are preferred for the same reason.
    """
    rows = list(csv.DictReader(open(panel, newline="", encoding="utf-8")))
    fieldnames = list(rows[0])
    cached = {os.path.basename(path)[:-4]
              for path in glob.glob(os.path.join(seed, "*.pdb"))}
    folded = [r for r in rows if r["expected_clean_sha256"] in cached]
    if len(folded) < 6:
        raise SystemExit(
            f"only {len(folded)} of the panel's rows are in {seed}; this suite needs six so "
            "that the cases reaching the folding loop finish in seconds"
        )
    folded.sort(key=lambda r: int(r["length"]))
    six = folded[:6]
    print(f"test manifest: six rows of lengths "
          f"{[int(r['length']) for r in six]}, all present in the seed cache")
    write_rows(os.path.join(workdir, "six.csv"), six, fieldnames)
    write_rows(os.path.join(workdir, "five.csv"), six[:5], fieldnames)
    return os.path.join(workdir, "six.csv"), os.path.join(workdir, "five.csv"), six


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--panel", required=True, help="the frozen panel manifest")
    parser.add_argument("--seed-cache", required=True, dest="seed_cache",
                        help="a cache directory of the production backend configuration")
    parser.add_argument("--workdir", required=True, help="scratch directory, emptied first")
    parser.add_argument("--python", default=sys.executable)
    parser.add_argument("--config-digest", default=CONFIG_DIGEST, dest="config_digest")
    args = parser.parse_args()

    # A fresh child directory, never the supplied path itself. Deleting what was handed in
    # removed an unrelated file before the suite had even checked its inputs, and a harness
    # that destroys a directory it was merely pointed at is its own hazard.
    parent = os.path.abspath(args.workdir)
    os.makedirs(parent, exist_ok=True)
    workdir = tempfile.mkdtemp(prefix="safeguards-", dir=parent)
    print(f"working in {workdir}")
    seed = os.path.abspath(args.seed_cache)
    six, five, six_rows = build_inputs(args.panel, seed, workdir)
    with open(six, "rb") as handle:
        import hashlib
        six_digest = hashlib.sha256(handle.read()).hexdigest()
    results = Results()

    def out(name):
        return os.path.join(workdir, name)

    print("\ninput checks, which run before the checkpoint is loaded")

    code, text = fold(args.python, "--manifest", five, "--outdir", out("a"),
                      "--expect-record-ids", six, "--blind")
    results.check("a manifest missing a row is refused against the frozen panel",
                  code == 1 and "do not match" in text, text[-300:])

    code, text = fold(args.python, "--manifest", six, "--outdir", out("b"),
                      "--limit", "0", "--blind")
    results.check("--limit 0 is refused", code == 1 and "not a row count" in text, text[-300:])

    code, text = fold(args.python, "--manifest", six, "--outdir", out("b2"),
                      "--limit", "-1", "--blind")
    results.check("--limit -1 is refused", code == 1 and "not a row count" in text, text[-300:])

    code, text = fold(args.python, "--manifest", six, "--outdir", out("c"),
                      "--expect-manifest-sha256", "0" * 64, "--blind")
    results.check("a manifest digest that does not match is refused",
                  code == 1 and "not the frozen one" in text, text[-300:])

    os.makedirs(out("d"))
    with open(os.path.join(out("d"), f"journal_{six_digest[:16]}.jsonl"), "w") as handle:
        handle.write(json.dumps({"journal_version": 1, "record_id": "x", "status": "ok"}) + "\n")
        handle.write("this line is not json\n")
        handle.write(json.dumps({"journal_version": 1, "record_id": "y", "status": "ok"}) + "\n")
    code, text = fold(args.python, "--manifest", six, "--outdir", out("d"), "--blind")
    results.check("a journal altered before its final line is refused",
                  code == 1 and "has been altered" in text, text[-300:])

    os.makedirs(out("d2"))
    with open(os.path.join(out("d2"), f"journal_{six_digest[:16]}.jsonl"), "w") as handle:
        handle.write(json.dumps({"journal_version": 99, "record_id": "x", "status": "ok"}) + "\n")
    code, text = fold(args.python, "--manifest", six, "--outdir", out("d2"), "--blind")
    results.check("a journal from another version is refused",
                  code == 1 and "journal version" in text, text[-300:])

    print("\njournal repair, which runs in process rather than through the backend")

    import importlib.util
    spec = importlib.util.spec_from_file_location("fold_module", FOLD)
    fold_module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fold_module)

    def journal_case(name, body, expect_ids, expect_refusal=False):
        path = os.path.join(workdir, f"journal_case_{name}.jsonl")
        with open(path, "wb") as handle:
            handle.write(body)
        try:
            first = sorted(fold_module.load_journal(path))
        except SystemExit as error:
            results.check(f"a journal {name} is refused", expect_refusal, str(error)[:200])
            return
        if expect_refusal:
            results.check(f"a journal {name} is refused", False, "it loaded instead")
            return
        fold_module.append_journal(path, {"journal_version": 1, "record_id": "appended",
                                          "status": "ok"})
        second = sorted(fold_module.load_journal(path))
        results.check(
            f"a journal {name} keeps {expect_ids} and accepts the next append",
            first == expect_ids and second == sorted(expect_ids + ["appended"]),
            f"first load {first}, second load {second}",
        )

    intact_line = b'{"journal_version":1,"record_id":"a","status":"ok"}\n'
    journal_case("torn mid record", intact_line + b'{"journal_version":1,"record_id":"b","sta',
                 ["a"])
    journal_case("whose last record lost only its newline",
                 intact_line + b'{"journal_version":1,"record_id":"b","status":"ok"}',
                 ["a", "b"])
    journal_case("corrupted before its last line",
                 intact_line + b"garbage\n" + intact_line, [], expect_refusal=True)

    print("\nbackend and cache checks")

    code, text = fold(args.python, "--manifest", six, "--outdir", out("g"), "--blind",
                      "--expect-config-digest", "deadbeefdeadbeef")
    results.check("a backend configuration digest that does not match is refused",
                  code == 1 and "cannot be pooled" in text, text[-300:])

    other = out("othercache/esmfold_v1_0000000000000000")
    os.makedirs(other)
    code, text = fold(args.python, "--manifest", six, "--outdir", out("h"), "--blind",
                      "--seed-cache", other)
    results.check("a cache from another backend configuration is refused as a seed",
                  code == 1 and "cannot seed this run" in text, text[-300:])

    print("\ncompletion checks")

    code, text = fold(args.python, "--manifest", six, "--outdir", out("f"), "--blind",
                      "--limit", "3", "--seed-cache", seed,
                      "--expect-config-digest", args.config_digest)
    results.check("a limited run writes no completion marker",
                  code == 0 and marker_count(out("f"), "COMPLETE") == 0
                  and "not complete" in text, text[-400:])

    os.makedirs(out("k"))
    blocked = six_rows[0]["record_id"]
    with open(os.path.join(out("k"), f"journal_{six_digest[:16]}.jsonl"), "w") as handle:
        for _ in range(2):
            handle.write(json.dumps({"journal_version": 1, "record_id": blocked,
                                     "status": "failed", "failure_reason": "simulated"}) + "\n")
    code, text = fold(args.python, "--manifest", six, "--outdir", out("k"), "--blind",
                      "--seed-cache", seed, "--expect-config-digest", args.config_digest)
    results.check("a record that already failed twice is not attempted again",
                  code == 1 and "retry budget exhausted" in text
                  and marker_count(out("k"), "COMPLETE") == 0, text[-400:])

    os.makedirs(out("k1"))
    with open(os.path.join(out("k1"), f"journal_{six_digest[:16]}.jsonl"), "w") as handle:
        handle.write(json.dumps({"journal_version": 1, "record_id": blocked,
                                 "status": "failed", "failure_reason": "simulated"}) + "\n")
    code, text = fold(args.python, "--manifest", six, "--outdir", out("k1"), "--blind",
                      "--seed-cache", seed, "--expect-config-digest", args.config_digest)
    results.check("a record that failed once is given its one retry",
                  code == 0 and marker_count(out("k1"), "COMPLETE") == 1
                  and "retry budget exhausted" not in text, text[-400:])

    code, text = fold(args.python, "--manifest", six, "--outdir", out("e"), "--blind",
                      "--seed-cache", seed, "--expect-record-ids", six,
                      "--expect-manifest-sha256", six_digest,
                      "--expect-config-digest", args.config_digest)
    results.check("a complete run under every pin writes its completion marker",
                  code == 0 and marker_count(out("e"), "COMPLETE") == 1, text[-400:])

    if marker_count(out("e"), "COMPLETE") == 1:
        marker = json.load(open(glob.glob(os.path.join(out("e"), "runs", "*", "COMPLETE"))[0]))
        results.check("the completion marker records full manifest coverage",
                      marker["covers_manifest"] is True
                      and marker["resolved_record_ids"] == marker["manifest_rows"] == 6,
                      json.dumps(marker))

    return results.report()


if __name__ == "__main__":
    raise SystemExit(main())

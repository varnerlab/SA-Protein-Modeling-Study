"""Freeze the two verified statistical runs, then check or restore the exact count files."""

import argparse
import hashlib
import io
import zipfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from census import OUT, ROOT, check, digest, read
from intact import BASE, DATA, REPORT, AUDIT, save, table

DEST = OUT/"reference-2026-12-22"
LOCK = "0ec37ded2beb172930d8a570c4e8a472b5841d5c9a9776b56834b58c814a98cc"


def fingerprint(buf):
    return hashlib.sha256(buf).hexdigest()


def archive(batch):
    filename, files = batch
    records = []
    with io.BytesIO() as buf:
        with zipfile.ZipFile(buf, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=4) as z:
            for name, source, expected, repeat in sorted(files):
                data = source.read_bytes()
                key = fingerprint(data)
                check(not expected or key == expected, ("hash mismatch", name))
                if repeat:
                    check(digest(repeat) == key, ("repeat mismatch", name))
                item = zipfile.ZipInfo(name, date_time=(2026, 12, 22, 0, 0, 0))
                z.writestr(item, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=4)
                records.append(dict(archive=filename, member=name, bytes=len(data), sha256=key,
                                    repeat_checked=int(bool(repeat))))
        save(DEST/filename, buf.getvalue(), True)
    return records


def create(original, intact):
    check(digest(BASE/"checksums.csv") == LOCK and digest(REPORT/"checksums.csv") == AUDIT, "reference manifests")
    sources = {}
    for manifest in (REPORT/"checksums.csv", BASE/"checksums.csv"):
        sources[manifest] = digest(manifest)
        for r in read(manifest):
            path = ROOT/r["file"]
            check(sources.setdefault(path, r["sha256"]) == r["sha256"], path)
    for path in [OUT.parent/"revision-priorities.md", *OUT.glob("*.md"), *OUT.glob("*/*.md"),
                 *OUT.glob("*.png"), *OUT.glob("*/*.png"), *Path(__file__).parent.glob("*.py"),
                 *Path(__file__).parent.glob("*.jl")]:
        if path.parent not in (DEST, OUT/"followup"):
            sources.setdefault(path, digest(path))
    batches = defaultdict(list)
    for path, key in sources.items():
        batches["records.zip"].append(("records/"+str(path.relative_to(ROOT)), path, key, None))
    extra = {(r["pfam"], r["fold"], r["control"]):r["sha256"]
             for name in ("comparators", "potts") for r in read(OUT/name/"fits.csv")}
    for label, directory, report in (("filtered", original, OUT), ("intact", intact, BASE)):
        inputs = read(DATA/"inputs.csv" if label == "intact" else OUT/"coded_inputs.csv")
        part = {pf: i//15+1 for i, pf in enumerate(sorted(r["pfam"] for r in inputs))}
        def store(pf, name, expected=""):
            batches[f"{label}-{part[pf]:02d}.zip"].append((label+"/"+name, directory/name, expected,
                                                         directory/"repeat"/name))
        for r in inputs:
            store(r["pfam"], "inputs/"+r["pfam"]+".bin", r.get("sha256") or r["hash"])
        for r in read(report/"fits.csv"):
            pf, j = r["pfam"], r["fold"]
            for ext in ("counts", "scores", "fit"):
                store(pf, f"fits/{pf}-{j}.{ext}", r.get(ext+"_sha256", ""))
            for m in ("potts", "profile", "add_one", "tree"):
                key = r[m+"_sha256"] if label == "intact" else extra[pf, j, m]
                branch = "potts" if m == "potts" else "additional"
                store(pf, f"{branch}/{pf}-{j}-{m}.npz", key)
    with ThreadPoolExecutor(8) as pool:
        index = [r for block in pool.map(archive, sorted(batches.items())) for r in block]
    check(sum(r["repeat_checked"] for r in index) == 9720, "incomplete reference")
    save(DEST/"members.csv", table(index), True)
    save(DEST/"archives.csv", table([dict(file=name, sha256=digest(DEST/name))
                                     for name in ["members.csv", *sorted(batches)]]), True)


def verify(folder=None):
    for r in read(DEST/"archives.csv"):
        check(digest(DEST/r["file"]) == r["sha256"], r["file"])
    batches = defaultdict(dict)
    for r in read(DEST/"members.csv"):
        name = r["member"]
        check(name not in batches[r["archive"]] and not Path(name).is_absolute() and ".." not in Path(name).parts, name)
        batches[r["archive"]][name] = r
    for filename, files in batches.items():
        with zipfile.ZipFile(DEST/filename) as z:
            check(sorted(z.namelist()) == sorted(files), filename)
            for name, r in files.items():
                data = z.read(name)
                check(len(data) == int(r["bytes"]) and fingerprint(data) == r["sha256"], name)
                if folder:
                    save(folder/name, data, True)
    print(len(batches), "archives verified,", sum(map(len, batches.values())), "files.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--create", type=Path, nargs=2, metavar=("FILTERED", "INTACT"))
    cli.add_argument("--restore", type=Path)
    args = cli.parse_args()
    if args.create:
        create(*args.create)
    verify(args.restore)

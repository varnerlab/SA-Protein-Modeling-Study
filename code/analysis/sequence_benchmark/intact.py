"""Rebuild or verify the intact natural intervals and their fixed, relabeled alignment tables."""

import argparse
import csv
import hashlib
import io
import random
import re
from collections import Counter
from pathlib import Path

import numpy as np
from Bio import SeqIO

from additional import fixed, pair_counts
from census import HISTORICAL, LETTER, OUT, ROOT, check, digest, families, parse, read
from integrity_check import OLD, REPORT, fingerprint, require_intact

BASE = OUT/"intact"
DATA = BASE/"data"
AUDIT = "eb5d7e04e48dba9f1c9a8ab0a462fa617f3f09e5dcc97a2e3ffbb74d6f2df47e"
PLAN = "25f3ace7c794a06c1d7b5814cf5f9e191d313c74b253b67f938aaf83dee7ab90"


def table(rows):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return buf.getvalue().encode()


def save(path, data, create):
    # A rebuild may add missing files but must never replace an existing run.
    if create and not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as dest:
            dest.write(data)
    check(path.read_bytes() == data, ("changed file", path))


def sources():
    check(digest(BASE/"plan.md") == PLAN and digest(REPORT/"checksums.csv") == AUDIT, "analysis lock")
    for r in read(REPORT/"checksums.csv"):
        check(digest(ROOT/r["file"]) == r["sha256"], r["file"])
    controls = {r["file"]: r["sha256"] for r in read(OLD/"controls/control_inputs.csv")}
    cohort = {r["pfam"]: r for r in read(OUT/"cohort.csv")}
    for pf, h, text, key in families(cohort):
        r = cohort.pop(pf)
        check(key == r["sha256"] and h["AC"] == r["version"], pf)
        yield pf, r["panel"], r["version"], text
    check(not cohort, "incomplete cohort")
    for pf in sorted({r["accession"].split(".")[0] for r in read(OLD/"controls/seeds.csv")}):
        path = HISTORICAL.parent/pf/(pf+"_seed.sto")
        check(digest(path) == controls[str(path.relative_to(ROOT))], path)
        text = path.read_text()
        yield pf, "historical", re.search(r"(?m)^#=GF AC\s+(\S+)", text)[1], text


def index(path, key="pfam"):
    rows = read(path)
    records = {(r[key].split(".")[0], int(r["index"])): r for r in rows}
    check(len(records) == len(rows), path)
    return records


def encode(pf, data, expected):
    # Reproduce the earlier site permutations before excluding any nonstandard row.
    rng = random.Random("site-labels-v1|"+pf)
    values = bytearray()
    for column in zip(*(s for _, _, s in data), strict=True):
        mapping = dict(zip(LETTER, rng.sample(range(1, 21), 20)))
        values.extend(mapping.get(c, 0 if c in ".-~" else 21) for c in column)
    check(hashlib.sha256(values).hexdigest() == expected["hash"], pf)
    return np.frombuffer(values, np.uint8).reshape((len(data), int(expected["width"])), order="F")


def split_check(raw, records):
    parts = np.array([r["fold"] for r in records])
    sizes = np.array([r["length"] for r in records])
    check(np.array_equal(sizes, (raw != 0).sum(1)) and raw.max() <= 20, "lost observations")
    check(set(parts) == {1, 2, 3, 4, 5}, "empty split")
    for key in ("source", "sha256", "component"):
        seen = {}
        for r in records:
            check(seen.setdefault(r[key], r["fold"]) == r["fold"], ("split overlap", r["id"]))
    eq, obs = pair_counts(raw, raw)
    linked = (5*obs >= 4*np.maximum.outer(sizes, sizes)) & (5*eq >= 4*obs)
    check(not np.any(linked & (parts[:, None] != parts)), ("close cross-split pair", records[0]["pfam"]))


def check_fasta(stream, records):
    for seq, r in zip(SeqIO.parse(stream, "fasta"), records, strict=True):
        raw = str(seq.seq)
        check(seq.id == seq.description == r["id"] and len(raw) == r["length"]
              and fingerprint(raw) == r["sha256"] and set(raw) <= set(LETTER), ("incorrect interval", r["id"]))


def archived_ids():
    # Index every archived Transformer row by family and file order, including reused names.
    entries = []
    for r in read(OLD/"data/sequence_inputs.csv"):
        if not r["file"].endswith("/msat_sequences.fasta"):
            continue
        path = ROOT/r["file"]
        check(digest(path) == r["sha256"], path)
        pf = path.parent.name
        with path.open() as stream:
            records = list(SeqIO.parse(stream, "fasta"))
        counts = Counter(rec.description for rec in records)
        check(len(records) == 150, pf)
        for i, rec in enumerate(records, 1):
            entries.append(dict(id=f"{pf}|msat|{i}", file=r["file"], index=i, original=rec.description,
                                header_uses=counts[rec.description], length=len(rec.seq),
                                sha256=fingerprint(str(rec.seq))))
    check(len(entries) == len({r["id"] for r in entries}) == 1200, "archive record count")
    check(len({r["file"] for r in entries if r["header_uses"] > 1}) == 6, "archive headers")
    return entries


def verify(create=False, scratch=None):
    dims = fixed()[0]
    parts = index(OUT/"partitions.csv")
    held = index(REPORT/"held.csv")
    full = index(REPORT/"full.csv")
    legacy = index(OLD/"controls/seeds.csv", "accession")
    ledger, inputs, matrices, seqs = [], [], {}, {}
    for pf, panel, version, text in sources():
        ac = dict(re.findall(r"(?m)^#=GS\s+(\S+)\s+AC\s+(\S+)", text))
        rows = parse(text)
        usable = []
        for i, (name, source, aligned) in enumerate(rows, 1):
            raw = aligned.translate(str.maketrans("", "", ".-~"))
            start, end = map(int, name.rsplit("/", 1)[-1].split("-"))
            check(1 <= start <= end and len(raw) == end-start+1 and source == ac[name].split(".")[0], name)
            other = "".join(c for c in raw if c not in LETTER)
            key = (pf, i)
            row_id = f"{version}|{i}|{name}"
            rec = dict(id=row_id, panel=panel, pfam=pf, index=i, name=name, source=source,
                       versioned_source=ac[name], length=len(raw), sha256=fingerprint(raw),
                       aligned_sha256=fingerprint(aligned), nonstandard=other, eligible=int(not other),
                       fold="", component="", corroboration="", confirmed="", prior_loss=0,
                       structural_control=0, archived_input="", archived_sha256="")
            if panel == "historical":
                a = legacy.pop(key)
                check((version, name, len(raw), fingerprint(raw), other) ==
                      (a["accession"], a["name"], int(a["seed_length"]), a["seed_sha256"], a["ambiguity"]), name)
                selected = int(a["stored_comparison"])
                same = a["seed_sha256"] == a["filtered_sha256"]
                check(same == (int(a["removed"]) == 0), name)
                if selected:
                    check(int(a["seed_match_ESMFold"]) == int(a["seed_match_AF2"]) == int(same), name)
                rec.update(prior_loss=int(a["removed"]), structural_control=selected,
                           archived_input="same_sequence" if same else "different_sequence",
                           archived_sha256=a["filtered_sha256"])
            else:
                a, b, c = parts.pop(key), held.pop(key), full.pop(key)
                require_intact(b, raw)
                check(name == a["name"] == b["name"] == c["name"] and source == a["source"]
                      and a["aligned_sha256"] == rec["aligned_sha256"] and a["partition"] == b["fold"]
                      and b["raw_ambiguous"] == other and c["conflicts"] == "0"
                      and c["versioned_source"] == ac[name] and int(c["length"]) == len(raw), name)
                rec.update(fold=int(a["partition"]), component=a["component"], prior_loss=int(b["removed"]),
                           corroboration=c["status"], confirmed=int(c["confirmed"]))
            ledger.append(rec)
            if not other:
                check(row_id not in seqs, row_id)
                seqs[row_id] = raw
                usable.append(rec)
        if panel != "historical":
            matrix = encode(pf, rows, dims[pf])[[r["index"]-1 for r in usable]]
            split_check(matrix, usable)
            matrices[pf] = matrix
            inputs.append(dict(pfam=pf, panel=panel, rows=len(matrix), width=matrix.shape[1],
                               indices=" ".join(str(r["index"]) for r in usable),
                               folds=" ".join(str(r["fold"]) for r in usable),
                               sha256=hashlib.sha256(matrix.tobytes(order="F")).hexdigest()))
    check(not (parts or held or full or legacy), "missing source records")
    ledger.sort(key=lambda r: (r["pfam"], r["index"]))
    inputs.sort(key=lambda r: r["pfam"])
    valid = [r for r in ledger if r["eligible"]]
    counts = Counter(r["panel"] for r in valid)
    controls = [r for r in valid if r["structural_control"]]
    check(counts == Counter(primary=6451, supplement=557, historical=918) and len(controls) == 376
          and sum(bool(r["prior_loss"]) for r in controls) == 162 and len(ledger) == 7938, counts)
    groups = {p: [r for r in valid if r["panel"] == p] for p in counts}
    groups["controls"] = controls
    for name, records in groups.items():
        path = DATA/(name+".fasta")
        buf = "".join(f">{r['id']}\n{seqs[r['id']]}\n" for r in records)
        save(path, buf.encode(), create)
        with path.open() as stream:
            check_fasta(stream, records)
    for name, records in [("ledger", ledger), ("controls", controls), ("inputs", inputs), ("archived_msat_ids", archived_ids()),
                          ("exceptions", [r for r in ledger if not r["eligible"]])]:
        save(DATA/(name+".csv"), table(records), create)
    if scratch:
        for pf, x in matrices.items():
            save(scratch/"inputs"/(pf+".bin"), x.tobytes(order="F"), True)
    print("Verified", dict(counts), "plus", len(ledger)-len(valid), "excluded rows.", len(controls), "controls.")
    return matrices, inputs, ledger


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true", help="Write missing natural data files once.")
    parser.add_argument("--scratch", type=Path, help="Verify or stage the locked statistical inputs.")
    args = parser.parse_args()
    verify(args.create, args.scratch)

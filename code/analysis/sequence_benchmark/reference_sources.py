"""Extract primary-family reference metadata from three public bulk files. No network access."""

import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path

from census import OUT, check, digest, read
from intact import save, table

REPORT = OUT / "structure-inventory"
DATA = REPORT / "sources"
SIFTS = "https://ftp.ebi.ac.uk/pub/databases/msd/sifts/flatfiles/tsv/"
PDB = "https://files.wwpdb.org/pub/pdb/derived_data/index/"
FILES = {
    "pdb_chain_pfam.tsv.gz": (SIFTS, "8e07eb4b04d2983b9031b1c07e35a23d11827ac91103b05642a0c7184a9bdc12"),
    "uniprot_segments_observed.tsv.gz": (SIFTS, "d7a043301fbe11ab606b205694c2d66912ad3f02ab9839fd188ea8a9284abaa3"),
    "entries.idx": (PDB, "ea0d13d5798eb1fc4eba688d5cecd8adcf5d6add2fdef90093265de9d11920db"),
}
LOCK = {
    "cohort.csv": "553b6626f9201fd451e4bd21c429b32d71ef5838dcd94319a7120cd515463f65",
    "intact/data/ledger.csv": "7bc75a08ad11805e5c4fc96f505506cf5664edc3fbaf2a8f0c57f24b76607cc0",
    "length-check/coverage.csv": "d0e986d5059ba15dfc85a90b5d4eb30b6ead4b82effd1f552ab3d88b857b1b8c",
}


def panel():
    for name, expected in LOCK.items():
        check(digest(OUT / name) == expected, name)
    families = {r["pfam"]: r for r in read(OUT / "cohort.csv") if r["panel"] == "primary"}
    rows = [r for r in read(OUT / "intact/data/ledger.csv") if r["panel"] == "primary"]
    check(len(families) == 120 and len(rows) == 6462 and set(r["pfam"] for r in rows) == set(families), "panel")
    return families, rows


def packed(rows):
    return gzip.compress(table(rows), compresslevel=6, mtime=0)


def unpack(name):
    with gzip.open(DATA / name, "rt", newline="") as file:
        return list(csv.DictReader(file))


def bulk(folder):
    families, rows = panel()
    provenance = []
    for name, (base, expected) in FILES.items():
        check(digest(folder / name) == expected, name)
        provenance.append(dict(url=base + name, release_date="2026-12-13", sha256=expected))
    with (folder / "entries.idx").open(encoding="latin1") as file:
        next(file)
        next(file)
        entries = {}
        for line in file:
            pdb, _, _, _, _, _, resolution, method = line.rstrip("\n").split("\t")
            check(pdb.lower() not in entries, pdb)
            entries[pdb.lower()] = (method, resolution if resolution not in ("NOT", "") else "")
    # Preserve repeated annotations. Rank each PDB only once during the subsequent screen.
    seeds = {r["source"] for r in rows}
    links = []
    keys = set()
    with gzip.open(folder / "pdb_chain_pfam.tsv.gz", "rt") as file:
        stamp = next(file)
        check("2026/12/13" in stamp, stamp)
        for r in csv.DictReader(file, delimiter="\t"):
            pf = r["PFAM_ID"]
            if pf not in families:
                continue
            pdb, chain, acc = r["PDB"], r["CHAIN"], r["SP_PRIMARY"]
            keys.add((pdb, chain, acc))
            method, res = entries[pdb]
            check(method and 0 <= float(r["COVERAGE"]) <= 1, r)
            links.append(dict(pfam=pf, pdb=pdb, auth_chain=chain, accession=acc, coverage=r["COVERAGE"],
                              seed_source=int(acc in seeds), method=method, resolution=res))
    domains = defaultdict(list)
    for r in rows:
        if r["eligible"] == "1":
            lo, hi = map(int, r["name"].rsplit("/", 1)[1].split("-"))
            check(hi - lo + 1 == int(r["length"]), r["id"])
            domains[r["source"]].append((r["pfam"], r["index"], lo, hi))
    # Keep observed polymer and UniProt ranges separate, including on chimeric chains.
    segments = defaultdict(list)
    with gzip.open(folder / "uniprot_segments_observed.tsv.gz", "rt") as file:
        check("2026/12/13" in next(file), "SIFTS observed release")
        next(file)
        for line in file:
            pdb, chain, acc, start, end, _, _, first, last = line.rstrip("\n").split("\t")
            key = (pdb, chain, acc)
            if key in keys or acc in domains:
                segments[key].append(tuple(map(int, (start, end, first, last))))
    overlaps, selected = [], []
    for (pdb, chain, acc), spans in sorted(segments.items()):
        keep = (pdb, chain, acc) in keys
        for family, index, lo, hi in domains[acc]:
            covered = {x for _, _, a, b in spans for x in range(max(lo, a), min(hi, b) + 1)}
            if covered:
                keep = True
                overlaps.append(dict(pfam=family, index=index, accession=acc, pdb=pdb, auth_chain=chain,
                                     start=lo, end=hi, overlap=len(covered), domain_length=hi - lo + 1))
        if keep:
            selected.extend(dict(pdb=pdb, auth_chain=chain, accession=acc, label_start=a, label_end=b,
                                 uniprot_start=c, uniprot_end=d) for a, b, c, d in spans)
    return provenance, links, selected, overlaps


def rank(r):
    return (-float(r["coverage"]), int(r["seed_source"]), float(r["resolution"] or "inf"),
            r["pdb"], r["auth_chain"], r["accession"])


def candidates():
    links = defaultdict(list)
    for row in unpack("links.csv.gz"):
        links[row["pfam"]].append(row)
    result = {}
    for family, rows in links.items():
        result[family] = []
        seen = set()
        for r in sorted(rows, key=rank):
            if r["pdb"] in seen:
                continue
            if len(seen) == 3 or (seen and float(r["coverage"]) < .8):
                break
            seen.add(r["pdb"])
            result[family].append(r)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    provenance, links, selected, overlaps = bulk(args.folder)
    save(DATA / "bulk.csv", table(provenance), args.create)
    for name, rows in [("links", links), ("segments", selected), ("seed", overlaps)]:
        path = DATA / (name + ".csv.gz")
        if args.create and not path.exists():
            save(path, packed(rows), True)
        check(gzip.decompress(path.read_bytes()) == table(rows), name)
        print(name, len(rows))
    print("families with links", len(candidates()))

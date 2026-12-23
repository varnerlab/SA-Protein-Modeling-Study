"""Check candidate accession intervals against the panel's own Pfam release without exporting residues."""

import argparse
import re
from collections import defaultdict

from integrity_full import FULL, blocks
from reference_sources import REPORT, check, digest, panel, save, table, unpack

DECISION = REPORT / "review"


def scan():
    cohort, _ = panel()
    wanted = defaultdict(set)
    for r in unpack("links.csv.gz"):
        wanted[r["pfam"]].add(r["accession"].encode())
    hits, seen = [], set()
    for index, (pf, version, raw) in enumerate(blocks(wanted), 1):
        if index % 2000 == 0:
            print(index, "families scanned", len(hits), "intervals", flush=True)
        if raw is None:
            continue
        check(pf not in seen and cohort[pf]["version"] == version, pf)
        seen.add(pf)
        count = int(re.search(rb"#=GF SQ\s+(\d+)", raw)[1])
        check(count == int(cohort[pf]["full"]), pf)
        for m in re.finditer(rb"(?m)^#=GS\s+(\S+)/(\d+)-(\d+)\s+AC\s+(\S+)", raw):
            source = m[4].split(b".")[0]
            if source in wanted[pf]:
                hits.append(dict(pfam=pf, version=version, accession=source.decode(),
                                 versioned=m[4].decode(), start=int(m[2]), end=int(m[3])))
    print(index, "full records", len(seen), "linked families", flush=True)
    check(seen == set(wanted), ("missing linked families", set(wanted) - seen))
    return sorted(hits, key=lambda x: (x["pfam"], x["accession"], x["start"], x["end"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    records = scan()
    save(DECISION / "release.csv", table(records), args.create)
    save(DECISION / "archive.csv", table([dict(archive=FULL.name, sha256=digest(FULL))]), args.create)
    print(len(records), "release intervals checked")

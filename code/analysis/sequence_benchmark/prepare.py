"""Check the locked rows and prepare site-local categorical data for aggregate statistics."""

import hashlib
import random
import sys
from collections import defaultdict
from pathlib import Path

from census import LETTER, OUT, check, digest, families, parse, read, write

LOCK = {"cohort.csv":"553b6626f9201fd451e4bd21c429b32d71ef5838dcd94319a7120cd515463f65",
        "partitions.csv":"6c834ced45a364f389c7c4b96c31086d117103f76e94b6945ca6f87d9ab7403b",
        "protocol.md":"c5b5f47c755741cdc57f0b49eece1287dcfc643f175cc6bdc4c06ae59d5e79c9"}


def prepare(folder):
    for name,expected in LOCK.items():
        check(digest(OUT/name)==expected,name)
    folder.mkdir(parents=True,exist_ok=True)
    rows=defaultdict(list)
    for r in read(OUT/"partitions.csv"):
        rows[r["pfam"]].append(r)
    scope={r["pfam"]:r for r in read(OUT/"cohort.csv")}
    results=[]
    for pf,_,text,key in families(scope):
        check(key==scope[pf]["sha256"],pf)
        data=parse(text)
        for (name,acc,seq),r in zip(data,rows[pf],strict=True):
            check((name,acc,hashlib.sha256(seq.encode()).hexdigest())==
                  (r["name"],r["source"],r["aligned_sha256"]),pf)
        # Use the same permutation for every row in a column. Unknown letters and gaps are distinct.
        rng=random.Random("site-labels-v1|"+pf)
        raw=bytearray()
        for col in zip(*(seq for _,_,seq in data),strict=True):
            labels=dict(zip(LETTER,rng.sample(range(1,21),20)))
            raw.extend(labels.get(c,0 if c in ".-~" else 21) for c in col)
        dest=folder/(pf+".bin")
        dest.write_bytes(raw)
        results.append(dict(pfam=pf,rows=len(data),width=len(data[0][2]),hash=digest(dest)))
    check(len(results)==len(scope)==135,"missing inputs")
    write("coded_inputs",sorted(results,key=lambda r:r["pfam"]))


if __name__=="__main__":
    prepare(Path(sys.argv[1]))

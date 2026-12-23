"""Check the direct decoder totals against pair counts and tabulate occupancy by training support."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

from census import check, digest, read
from intact import BASE, DATA, save, table, verify
from score import METHODS, N


def check_occupancy(folder, create):
    verify(scratch=folder)
    maximum = defaultdict(int)
    all_rows = defaultdict(int)
    for r in read(DATA/"ledger.csv"):
        pf = r["pfam"]
        all_rows[pf] = max(all_rows[pf], int(r["length"]))
        if int(r["eligible"]):
            maximum[pf] = max(maximum[pf], int(r["length"]))
    totals = defaultdict(Counter)
    support = defaultdict(Counter)
    for r in read(BASE/"fits.csv"):
        pf, j = r["pfam"], r["fold"]
        prefix = folder/"fits"/f"{pf}-{j}"
        for ext in ("counts", "scores"):
            check(digest(prefix.with_suffix("."+ext)) == r[ext+"_sha256"], prefix)
        # Each pair stores two unsigned integers. The self-match count gives the length independently.
        pairs = np.fromfile(prefix.with_suffix(".counts"), "<u2").reshape(-1, 2)
        n, h = int(r["n"]), int(r["held"])
        offset = h*(n+h)
        for method in METHODS:
            length = pairs[offset:offset+N*N:N+1, 0]
            offset += N*(N+n+h)
            direct, = read(Path(str(prefix)+"."+method+".length"))
            check(direct["method"] == method and int(direct["limit"]) == maximum[pf]
                  and int(direct["longer"]) == np.sum(length > maximum[pf])
                  and int(direct["occupied"]) == length.sum(), ("direct lengths", prefix, method))
            totals[pf, method].update(outputs=N, occupied=int(length.sum()), longer=int(direct["longer"]),
                                      longer_all=int((length > all_rows[pf]).sum()))
            bands = read(Path(str(prefix)+"."+method+".support"))
            check(len(bands) == 3 and sum(int(b["output_observed"]) for b in bands) == length.sum()
                  and sum(int(b["train_observed"]) for b in bands) == int(r["training_labels"]), prefix)
            for b in bands:
                check(b["method"] == method, prefix)
                support[r["panel"], method, b["band"]].update({k: int(b[k]) for k in
                    ("columns", "train_observed", "train_total", "output_observed", "output_total")})
        check(offset == len(pairs), prefix)
    lengths = []
    for r in read(BASE/"family.csv"):
        if r["view"] != "intact_union" or r["method"] not in METHODS:
            continue
        pf, m = r["pfam"], r["method"]
        a = totals[pf, m]
        check(a["longer"] == int(r["longer_than_max"]) and a["outputs"] == 5*N, (pf, m))
        lengths.append(dict(pfam=pf, panel=r["panel"], method=m, longest_eligible=maximum[pf],
                            longest_all=all_rows[pf], **a))
    rows = [dict(panel=p, method=m, support=b, **r, train_fraction=r["train_observed"]/r["train_total"],
                 output_fraction=r["output_observed"]/r["output_total"]) for (p, m, b), r in support.items()]
    check(len(lengths) == 810 and len(rows) == 36, "support coverage")
    save(BASE/"lengths.csv", table(lengths), create)
    save(BASE/"support.csv", table(rows), create)
    print("Direct occupancy and self-match counts agree in every fold for all six Julia methods.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    check_occupancy(args.folder, args.create)

"""Bound replacement of the shortened controls while holding all other archive scores fixed."""

import statistics as st
from collections import defaultdict

from backend_check import OUT, write
from references import OUT as STRUCT, check, read


def main():
    domains, lost = defaultdict(list), defaultdict(dict)
    for d in read(STRUCT/"manifest_v1.csv"):
        if d["analysis"] == "primary":
            domains[d["family"]].append(int(d["observed"]))
    for r in read(OUT/"seeds.csv"):
        if r["stored_comparison"] == "1" and r["status"] == "shortened":
            lost[r["family"]][r["index"]] = int(r["seed_length"])
    archive = read(STRUCT/"observations.csv")
    results = []
    for r in read(OUT/"filtering.csv"):
        f = r["family"]
        missing = lost[f]
        for p in ("ESMFold", "AF2"):
            rows = [a for a in archive if a["family"] == f and a["predictor"] == p]
            gen = [a for a in rows if a["method"] == "SA generation"]
            controls = [a for a in rows if a["method"] == "Stored"]
            same = [a for a in controls if a["index"] not in missing]
            shortened = [a for a in controls if a["index"] in missing]
            n, m = len(controls), len(shortened)
            check(m == len(missing) == int(r["shortened"]) and n == int(r["stored"]), f)
            for k in ("tm_ref", "tm_query"):
                # Each aligned residue contributes at most one. Allow half of a five-decimal output unit.
                def ceiling(length):
                    return st.mean(min(1., min(length,d)/(d if k=="tm_ref" else length)+.000005)
                                   for d in domains[f])

                check(all(float(a[k]) <= ceiling(int(a["query_length"]))+1e-12 for a in gen+controls), f)
                sa = st.mean(float(a[k]) for a in gen)
                fixed = sum(float(a[k]) for a in same)
                filtered = st.mean(float(a[k]) for a in shortened)
                target = (n*sa-fixed)/m
                cap = st.mean(ceiling(length) for length in missing.values())
                original = sa-st.mean(float(a[k]) for a in controls)
                check(abs((target-filtered)*m/n-original) <= 1e-12, f)
                results.append(dict(family=f, predictor=p, metric=k, n=n, missing=m, sa=sa, archived_delta=original,
                                    missing_filtered=filtered, mean_to_tie=target, change_to_tie=target-filtered,
                                    max_mean=cap, min_delta=sa-(fixed+m*cap)/n, max_delta=sa-fixed/n,
                                    positive_for_all=int(target > cap)))
    write("replacement_bounds", results)
    print(len(results), "conditional checks")


if __name__ == "__main__":
    main()

"""Independently check score aggregation, original labels, sampling units and adjusted tests."""

import itertools
import math
import re
from collections import defaultdict
from statistics import mean

from references import OUT, ROOT, SV, check, digest, read
from score import verify


def close(x, y):
    check(abs(float(x)-float(y)) < 1e-10, (x,y))


def main():
    history, domains = verify()
    observed = read(OUT/"observations.csv")
    detail = read(OUT/"domain_scores.csv")
    check(len(observed) == len(history) and len(detail) == 9636, "Inventory changed")
    for source in read(OUT/"confidence_inputs.csv"):
        check(digest(ROOT/source["file"]) == source["sha256"], source["file"])
    by_id = defaultdict(dict)
    for r in detail:
        check(int(r["aligned"]) <= min(int(r["ref_length"]), int(r["query_length"])), "coverage")
        close(r["ref_coverage"], int(r["aligned"])/int(r["ref_length"]))
        close(r["query_coverage"], int(r["aligned"])/int(r["query_length"]))
        by_id[r["observation"]][r["domain"]] = r
    for h, r in zip(history, observed, strict=True):
        check(all(r[k] == h[k] for k in h), "Join mismatch")
        group = by_id[r["observation"]]
        check(set(group) == {d["domain"] for d in domains[r["family"]]}, "missing domain")
        primary = [d for d in group.values() if d["analysis"] == "primary"]
        for key in ("tm_ref","tm_query","rmsd","ref_coverage","query_coverage","aligned"):
            close(r[key],mean(float(d[key]) for d in primary))
    pairs = read(OUT/"predictor_pairs.csv")
    check(len(pairs) == len({p["af_observation"] for p in pairs}) == 776, "pair counts")
    for p in pairs:
        a, b = [observed[int(p[key])-1] for key in ("af_observation","esm_observation")]
        for key in ("family","method","index","sequence_sha256"):
            check(a[key] == b[key] == p[key], key)
        close(p["delta_tm_ref"],float(a["tm_ref"])-float(b["tm_ref"]))
    # Reconstruct the values printed by the historical gallery to their published precision.
    script = (SV/"render_structure_figure_v2.py").read_text()
    labels = {k:(int(conf),float(rmsd)) for k,conf,rmsd in
              re.findall(r'\("(PF\d+)",.*?pLDDT=(\d+), RMSD=([\d.]+)',script)}
    legacy = read(OUT/"legacy_gallery.csv")
    check(len(labels) == len(legacy) == 8, "Gallery inventory")
    for item in legacy:
        code = domains[item["family"]][0]["pfam"]
        values = round(float(item["plddt_ca"])),round(float(item["old_rmsd"]),1)
        check(labels[code] == values, (code,values))
    # Derive the five-output blocks from file order and count sign assignments by subset sums.
    tests = defaultdict(list)
    for r in read(OUT/"contrasts.csv"):
        group = [v for v in observed if v["family"] == r["family"] and v["predictor"] == r["predictor"]]
        a, s = [[float(v[r["metric"]]) for v in sorted(group,key=lambda row:int(row["index"]))
                 if v["method"] == m] for m in ("SA generation", "Stored")]
        close(mean(a)-mean(s), r["difference"])
        d = [mean(a[i:i+5])-mean(s) for i in range(0,50,5)]
        total = sum(d)
        extreme = sum(abs(total-2*sum(part)) >= abs(total)-1e-11 for n in range(11)
                      for part in itertools.combinations(d,n))
        close(extreme/1024, r["conditional_p"])
        tests[r["predictor"],r["metric"]].append(r)
    check(len(tests) == 4, "Correction groups")
    for batch in tests.values():
        check(len(batch) == 8, "Correction size")
        ordered = sorted(batch,key=lambda r:float(r["conditional_p"]))
        for i, r in enumerate(ordered):
            close(r["conditional_q"], min(float(ordered[j]["conditional_p"])*8/(j+1) for j in range(i,8)))
    print("Verified all domain averages, 776 predictor pairs, eight historical gallery labels and 32 adjusted tests.")


if __name__ == "__main__":
    main()

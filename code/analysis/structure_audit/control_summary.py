"""Summarize paired checks, retaining the planned observation denominator and duplicate inputs."""

from collections import defaultdict

import numpy as np

from backend_check import OUT, failures, panel, write
from references import ROOT, OUT as STRUCT, check, digest, read


def reference_repeats():
    groups = defaultdict(set)
    for r in read(STRUCT/"observations.csv"):
        if r["predictor"] == "ESMFold":
            groups[r["sequence_sha256"]].add(digest(ROOT/r["file"]))
    check(len(groups)==1272 and all(len(x)==1 for x in groups.values()),"archive repeats")


def summarize():
    reference_repeats()
    pairs = read(OUT/"backend_pairs.csv")
    plan = panel()
    keys = {r["observation"]:r["sequence_sha256"] for r in plan}
    full = len(plan)
    unique = {}
    for r in pairs:
        key = keys[r["observation"]]
        prior = unique.setdefault(key, r)
        check(prior["pdb_sha256"]==r["pdb_sha256"],key)
    stats = []
    for label, data, n in [("planned_rows",pairs,full),("unique_sensitivity",list(unique.values()),len(set(keys.values())))]:
        missed = sum(float(r["direct"]) < .99 for r in data)
        row = dict(unit=label,planned=n,completed=len(data),direct_below_099=missed,
                   best_possible_rate=(n-missed)/n, min_direct=min(float(r["direct"]) for r in data))
        for metric in ("ca","ref"):
            values = [abs(float(r["delta_"+metric])) for r in data]
            row["median_abs_"+metric],row["p95_abs_"+metric]=np.quantile(values,[.5,.95])
            row["max_abs_"+metric]=max(values)
            row["crossings_"+metric]=sum(int(r["flip_"+metric]) for r in data)
        problems=failures(data,n)
        row["decision"]="failed" if problems else ("passed" if len(data)==n else "inconclusive")
        row["failed_checks"]="|".join(problems)
        stats.append(row)
    write("backend_summary",stats)
    pilot = defaultdict(dict)
    for r in read(OUT/"pilot_scores.csv"):
        pilot[r["family"]][r["method"]] = r
    changes = []
    for f, data in pilot.items():
        for a,b in (("intact","filtered"),("SA","consensus_noise")):
            row=dict(family=f,first=a,second=b,first_index=data[a]["index"],second_index=data[b]["index"])
            for k in ("length","tm_ref","tm_query","ref_coverage","query_coverage","new_ca"):
                row["delta_"+k]=float(data[a][k])-float(data[b][k])
            changes.append(row)
    check(len(changes)==16, "pilot pairs")
    write("pilot_differences",changes)
    print(stats[0]["decision"],len(pairs),"of",full,"paired checks,",len(unique),"distinct.")


if __name__ == "__main__":
    summarize()

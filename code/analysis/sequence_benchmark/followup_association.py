"""Collect equal-fold correlations and paired family contrasts against the held-out reference."""

from pathlib import Path
from collections import defaultdict
import sys

import numpy as np

from census import OUT, check, read, digest
from followup_gaps import REPORT, reference
from followup_scores import PLAN, summarize
from intact import BASE, save, table


def main(folder):
    check(digest(REPORT/"plan.md") == PLAN, "changed analysis plan")
    cohort = {r["pfam"]: r for r in read(OUT/"cohort.csv")}
    natural = read(BASE/"reference_folds.csv")
    profile = read(REPORT/"profile_folds.csv")
    folds, raw_records, family = [], [], []
    data = defaultdict(list)
    for i, (r, nat, hmm) in enumerate(zip(reference(), natural, profile, strict=True), 1):
        stats = read(folder/"association"/f"{i}.csv")
        check([int(s["rep"]) for s in stats] == list(range(10)), ("missing permutation", i))
        check(all((s["pfam"], s["fold"]) == (r["pfam"], r["fold"]) for s in [nat, hmm, *stats]), i)
        raw_records.extend(stats)
        entry = dict(pfam=r["pfam"], panel=r["panel"], fold=r["fold"], sites=nat["sites"])
        values = np.array([[s["raw"], s["apc"]] for s in [nat, hmm, *stats]], dtype=float)
        check(np.isfinite(values).all() and (abs(values) < 1+1.e-10).all(), i)
        for k, key in enumerate(("raw", "apc")):
            for model, x in zip(("natural", "profile", "SA"), values[:3], strict=True):
                entry[key+"_"+model] = x[k]
            entry[key+"_null"] = np.median(values[3:, k])
        folds.append(entry)
        data[r["pfam"]].append(values)
    for pf, estimates in data.items():
        check(len(estimates) == 5, pf)
        row = {key: cohort[pf][key] for key in ("pfam", "panel", "depth_band", "length_band")}
        averages = np.mean(estimates, axis=0)
        for k, label in enumerate(("raw", "apc")):
            natural, hmm, sa, *null = averages[:, k]
            center = np.median(null)
            for metric, value in [("natural", natural), ("profile", hmm), ("SA", sa), ("null", center),
                                  ("SA_minus_null", sa-center), ("SA_minus_profile", sa-hmm),
                                  ("SA_minus_natural", sa-natural), ("null_min", min(null)), ("null_max", max(null))]:
                row[label+"_"+metric] = value
        family.append(row)
    summaries = []
    for key in ("raw", "apc"):
        summaries.extend(summarize(key, family, [key+"_"+k for k in
            ("natural", "profile", "SA", "null", "SA_minus_null", "SA_minus_profile", "SA_minus_natural")]))
    check(len(raw_records) == 6750 and len(family) == 135, "missing association scores")
    for name, rows in [("association_runs", raw_records), ("association_folds", folds),
                       ("association_family", family), ("association_summary", summaries)]:
        save(REPORT/(name+".csv"), table(rows), True)
    print("Collected", len(raw_records), "SA runs and", len(profile), "matched profile comparisons.")


if __name__ == "__main__":
    main(Path(sys.argv[1]))

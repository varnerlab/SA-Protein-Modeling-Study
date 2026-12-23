"""Cross-check the family roster, timing totals and the link between historical inputs and budget counts."""

from collections import Counter, defaultdict
from math import isclose

from reference_release import DECISION
from reference_sources import check, panel, read


def verify():
    original, ledger = panel()
    decisions = {r["pfam"]: r for r in read(DECISION / "decisions.csv")}
    check(original.keys() == decisions.keys() and len(decisions) == 120, "family set changed")
    references = {f for f, r in decisions.items() if r["pdb"]}
    check(len(references) == 79, "reference roster")
    header = {r["pfam"]: r for r in read(DECISION / "headers.csv")}
    intervals = Counter(r["pfam"] for r in read(DECISION / "overlap.csv"))
    check(header.keys() == references == intervals.keys(), "missing checks")
    natural = Counter((r["pfam"], r["fold"]) for r in ledger
                      if r["pfam"] in references and r["eligible"] == "1"
                      and r["source"] != decisions[r["pfam"]]["accession"])
    for f, r in decisions.items():
        if f in references:
            check(intervals[f] == int(r["intervals"]), f)
        if r["group"] == "main":
            h = header[f]
            check(h["ca_count"] == h["header_accession_ca"] and not h["differences"], f)
            check(float(h["resolution"]) <= 3.5 and r["inventory"] == "candidate", f)
            check(not r["shared_folds"] and r["nonstandard_seed"] == "0", f)
            check(set(r["evidence"].split()) == {"supported"}, f)
    groups = defaultdict(list)
    for r in read(DECISION / "workload.csv"):
        f, fold, scenario = r["pfam"], r["fold"], r["scenario"]
        d = decisions[f]
        n = 30 if scenario == "one_per_chain" else 60
        check(int(r["sa"]) == int(r["consensus"]) == n and int(r["natural"]) == natural[f, fold], f)
        check(int(r["gross"]) == 2*n + natural[f, fold] and 0 < int(r["distinct"]) <= int(r["gross"]), f)
        check(d["group"] == r["group"] and d["group"] in ("main", "sensitivity"), f)
        groups["with_sensitivity", scenario].append(r)
        if d["group"] == "main":
            groups["main", scenario].append(r)
        if d["pilot"] == "1" and fold == "1" and n == 30:
            groups["pilot_with_references", scenario].append(r)
    check(len(groups) == 5, "budget scenarios")
    for total in read(DECISION / "budget.csv"):
        name, scenario = total["subset"], total["scenario"]
        rows = groups.pop((name, scenario))
        check(len(rows) == len({(r["pfam"], r["fold"]) for r in rows}) == int(total["splits"]), name)
        check(len({r["pfam"] for r in rows}) == int(total["families"]), name)
        for k in ("sa", "consensus", "natural", "gross", "distinct", "timing_gap", "outside",
                  "power_2_hours", "power_3_hours", "linear_bridge_hours", "gross_hours"):
            check(isclose(sum(float(r[k]) for r in rows), float(total[k]), abs_tol=2e-6), k)
    check(not groups, "incomplete budget")
    print("Verified all 120 family decisions and five budget scenarios.")


if __name__ == "__main__":
    verify()

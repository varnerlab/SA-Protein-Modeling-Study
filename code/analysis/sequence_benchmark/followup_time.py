"""Time the six paired cases serially using the archived comparison routines."""

from collections import defaultdict
import argparse
import gc
from pathlib import Path
from statistics import median
import subprocess
from unittest.mock import patch

import numpy as np
from threadpoolctl import threadpool_limits, threadpool_info

import potts
from census import OUT, check, digest, read
from followup_gaps import REPORT, reference
from followup_scores import PLAN
from intact import table, save
from intact_run import split_inputs


def panel():
    cells = defaultdict(list)
    metadata = {r["pfam"]: r for r in read(OUT/"cohort.csv")}
    for row in reference():
        if row["panel"] == "primary" and row["fold"] == "1":
            c = metadata[row["pfam"]]
            cells[c["depth_band"], c["length_band"]].append(row)
    check(len(cells) == 6 and all(len(rows) == 20 for rows in cells.values()), "timing cells")
    return [(k, sorted(rows, key=lambda x: (int(x["width"]), x["pfam"]))[9]) for k, rows in sorted(cells.items())]


def main(folder, record):
    check(digest(REPORT/"plan.md") == PLAN, "timing rules")
    check(digest(potts.SOURCE) == "54d3bee4f8acf4ba094ff37306fe68a3ba6e0dc489e04c19b29bd1a992b88ff4",
          "comparison source")
    # Compile the same bounds as in the intact run before the first warm-up.
    code = potts.SOURCE.read_text().replace("353", "603")
    subprocess.run(["clang++", "-x", "c++", "-std=c++17", "-O3", "-dynamiclib", "-",
                    "-o", folder/"potts_counts.dylib"], input=code.encode(), check=True)
    rows = read(folder/"sa_times.csv")
    selected = panel()
    check(len(rows) == 18 and {r["pfam"] for r in rows} == {r["pfam"] for _, r in selected}, "SA cases")
    summary = []
    for (depth, band), fit in selected:
        pf = fit["pfam"]
        path = folder/"potts"/f"{pf}-1-potts.npz"
        check(digest(path) == fit["potts_sha256"], path)
        for rep in range(4):
            gc.collect()
            with patch.object(potts, "split_inputs", split_inputs):
                result, elapsed = potts.evaluate(folder, pf, 1)
            with np.load(path) as saved:
                check(all(np.array_equal(v, saved[k]) for k, v in result.items()), ("timed mismatch", pf, rep))
            if rep:
                rows.append(dict(pfam=pf, fold=1, method="potts", rep=rep, **elapsed))
        detail = dict(pfam=pf, fold=1, depth_band=depth, length_band=band, n=fit["n"], width=fit["width"])
        for method in ("SA", "potts"):
            case = [r for r in rows if r["method"] == method and r["pfam"] == pf]
            check(sorted(int(r["rep"]) for r in case) == [1, 2, 3], pf)
            for key in ("fit_s", "draw_s", "total_s"):
                detail[method+"_"+key] = median(float(r[key]) for r in case)
        detail["potts_over_SA"] = detail["potts_total_s"]/detail["SA_total_s"]
        summary.append(detail)
        print(pf, fit["width"], round(detail["potts_over_SA"], 2), flush=True)
    destination = REPORT if record else folder/"timing"
    save(destination/"times.csv", table(rows), True)
    save(destination/"speed.csv", table(summary), True)
    print("Median paired ratio", median(r["potts_over_SA"] for r in summary))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--record", action="store_true", help="Save the original measurements once.")
    args = cli.parse_args()
    with threadpool_limits(limits=1):
        check(all(r["num_threads"] == 1 for r in threadpool_info()), "numerical library threads")
        main(args.folder.resolve(), args.record)

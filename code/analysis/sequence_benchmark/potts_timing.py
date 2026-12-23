"""Serial measurements on six preselected folds. Compare every replicate to the primary counts."""

import gc
from pathlib import Path
from statistics import median
import sys

import numpy as np
from threadpoolctl import threadpool_info, threadpool_limits

from potts import OUT, evaluate, fixed, panel, read, check
from potts_validate import write


def measure(folder):
    selected=panel()
    rows=read(folder/"sa-times-3.csv")
    check(len(rows)==18 and {r["pfam"] for r in rows}=={pf for pf,_ in selected},"SA panel")
    meta={r["pfam"]:r for r in read(OUT/"cohort.csv")}
    summary=[]
    for pf,j in selected:
        fit=fixed()[2][pf,j]
        for rep in range(4):
            gc.collect()
            counts,seconds=evaluate(folder,pf,j)
            with np.load(folder/"potts"/f"{pf}-{j}-potts.npz") as previous:
                check(all(np.array_equal(previous[k],v) for k,v in counts.items()),(pf,rep))
            if rep:
                rows.append(dict(pfam=pf,fold=j,method="potts",rep=rep,**seconds))
        r=meta[pf]
        detail=dict(pfam=pf,fold=j,depth_band=r["depth_band"],length_band=r["length_band"],
                    n=fit["n"],width=fit["width"])
        for method in ("SA","potts"):
            data=[row for row in rows if row["pfam"]==pf and row["method"]==method]
            check(sorted(int(row["rep"]) for row in data)==[1,2,3],pf)
            for field in ("fit_s","draw_s","total_s"):
                detail[method+"_"+field]=median(float(row[field]) for row in data)
        detail["potts_over_SA"]=detail["potts_total_s"]/detail["SA_total_s"]
        summary.append(detail)
        print(pf,round(detail["potts_over_SA"],2),flush=True)
    write("times",rows)
    write("speed",summary)


if __name__=="__main__":
    with threadpool_limits(limits=1):
        check(all(x["num_threads"]==1 for x in threadpool_info()),"numerical library threads")
        measure(Path(sys.argv[1]))

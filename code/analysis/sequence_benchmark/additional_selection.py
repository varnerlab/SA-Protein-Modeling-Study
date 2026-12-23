"""Exploratory check of how the matched tree comparison changes the population under study."""

from collections import defaultdict
from pathlib import Path
import sys

import numpy as np

from additional import REPORT
from additional_scores import load_counts, write
from census import OUT, read, check
from score import nearest, view
from verify import same, integers


def main(folder):
    pairs={(r["pfam"],r["view"]):r for r in read(REPORT/"paired.csv")
           if r["panel"]=="primary" and r["control"]=="tree"}
    fits=[r for r in read(REPORT/"fits.csv") if r["panel"]=="primary" and r["control"]=="tree"]
    by_family=defaultdict(list)
    for r in fits:
        by_family[r["pfam"]].append(r)
    detail=[]
    for pf,folds in by_family.items():
        matched=pairs[pf,"matched"]
        full=pairs[pf,"full"]
        eligible=int(matched["eligible"])
        label=full["depth_band"]
        detail.append(dict(pfam=pf,depth_band=label,stage="all",folds=5,domains=int(full["reverse_valid"]),
                           reverse=float(full["reverse"])))
        if not eligible:
            continue
        detail.append(dict(detail[-1],stage="eligible_families"))
        same_folds=[]
        same_domains=[]
        matched_domains=[]
        forward=[]
        for r in folds:
            if not int(r["accepted"]):
                continue
            j=int(r["fold"])
            fit,_,_,methods=view(folder,pf,j)
            sa=methods["SA"][3]
            other=load_counts(folder/"additional"/f"{pf}-{j}-tree.npz",fit)[0][3]
            a=sa[integers(r["sa_rows"])]
            b=other[integers(r["control_rows"])]
            x,y=nearest(sa.T),nearest(other.T)
            u,v=nearest(a.T),nearest(b.T)
            full_ok=np.isfinite(x)&np.isfinite(y)
            paired_ok=np.isfinite(u)&np.isfinite(v)
            check(np.all(~paired_ok|full_ok),(pf,j))
            same_folds.extend(x[full_ok]-y[full_ok])
            same_domains.extend(x[paired_ok]-y[paired_ok])
            matched_domains.extend(u[paired_ok]-v[paired_ok])
            # Discard both members of a training match if either lacks an eligible test comparison.
            x,y=nearest(a),nearest(b)
            ok=np.isfinite(x)&np.isfinite(y)
            forward.extend(x[ok]-y[ok])
        for step,data in (("eligible_folds",same_folds),("same_domains",same_domains),("matched",matched_domains)):
            detail.append(dict(pfam=pf,depth_band=label,stage=step,folds=int(matched["admitted"]),
                               domains=len(data),reverse=np.mean(data)))
        same(detail[-1]["reverse"],matched["reverse"])
        check(len(matched_domains)==int(matched["reverse_valid"]),pf)
        detail[-1].update(output_pairs=len(forward),paired_forward=np.mean(forward))
    for row in detail:
        row.setdefault("output_pairs","")
        row.setdefault("paired_forward","")
    write("selection",detail)
    rows=[]
    for stage in dict.fromkeys(r["stage"] for r in detail):
        for band in ("primary","20-50","51-100"):
            d=[r for r in detail if r["stage"]==stage and band in ("primary",r["depth_band"])]
            rows.append(dict(stage=stage,band=band,families=len(d),folds=sum(r["folds"] for r in d),
                             domains=sum(r["domains"] for r in d),reverse=np.median([r["reverse"] for r in d]),
                             paired_forward=np.median([r["paired_forward"] for r in d]) if stage=="matched" else "",
                             output_pairs=sum(r["output_pairs"] for r in d) if stage=="matched" else ""))
    write("selection_summary",rows)


if __name__=="__main__":
    main(Path(sys.argv[1]))

"""Comparison of the full benchmark with cleaner held-out subsets, without refitting models."""

from collections import defaultdict
from pathlib import Path
import sys
import numpy as np

from additional_scores import write, load_counts
from census import OUT, check, read, digest
from integrity import REPORT
from score import nearest, pair_values, view
from verify import interpolated, same

METHODS=("consensus_noise","tree","potts")
METRICS=("error","forward","reverse")


def summarize(cells):
    # Diversity uses only common folds supplying a test pair. Nearest identity uses all retained folds.
    use=[r for r in cells if len(r[0]) and len(r[1]) and len(r[2])]
    count=sum(len(r[0]) for r in use)
    ok=len(use)>=3 and count>=10
    row=dict(eligible=int(ok),folds=len(use),test_pairs=count,test_rows=sum(r[3] for r in cells),
             sa_valid=sum(len(r[4]) for r in cells),other_valid=sum(len(r[5]) for r in cells),
             reverse_valid=sum(len(r[6]) for r in cells),error="",forward="",reverse="")
    if ok:
        target,sa,other=[interpolated(np.concatenate([r[k] for r in use])) for k in range(3)]
        row["error"]=abs(target-sa).mean()-abs(target-other).mean()
        check(min(row["sa_valid"],row["other_valid"],row["reverse_valid"])>0,"empty proximity endpoint")
        a,b,rev=[np.concatenate([r[k] for r in cells]) for k in range(4,7)]
        row.update(forward=a.mean()-b.mean(),reverse=rev.mean())
    return row


def run(folder):
    held=defaultdict(list)
    for r in read(REPORT/"held.csv"):
        held[r["pfam"],int(r["fold"])].append(r)
    # Two post hoc family checks use whole families, without selecting any rows within a fit.
    incomplete={r["pfam"] for r in read(REPORT/"full.csv") if int(r["confirmed"])!=int(r["length"])}
    lossy={r["pfam"] for r in read(REPORT/"training.csv") if r["intact"]!=r["pool"]}
    lossy.update(r["pfam"] for rows in held.values() for r in rows if r["fully_observed"]!="1")
    controls={}
    paths={"tree":("comparators","additional"),"potts":("potts","potts")}
    for m,(report,scratch) in paths.items():
        for r in read(OUT/report/"fits.csv"):
            if r["control"]==m:
                controls[r["pfam"],int(r["fold"]),m]=(folder/scratch/(r["pfam"]+"-"+r["fold"]+"-"+m+".npz"),r["sha256"])
    reference={}
    for r in read(OUT/"paired.csv"):
        if r["view"]=="full":
            reference[r["pfam"],"consensus_noise"]=(-float(r["error_advantage"]),r["output_to_test"],r["test_to_output"])
    for m,(report,_) in paths.items():
        for r in read(OUT/report/"paired.csv"):
            if r["view"]=="full" and r["control"]==m:
                reference[r["pfam"],m]=(r["error"],r["test_nn"],r["reverse"])
    detail=[]
    for family in read(OUT/"cohort.csv"):
        pf=family["pfam"]
        if family["panel"]!="primary":
            continue
        unambiguous=int(family["ambiguous_rows"])==0
        records=defaultdict(list)
        for j in range(1,6):
            fit,test,_,data=view(folder,pf,j)
            rows=held[pf,j]
            check(len(rows)==len(test),pf)
            for m in paths:
                path,key=controls[pf,j,m]
                check(digest(path)==key,path)
                data[m]=load_counts(path,fit)[0]
            within={k:pair_values(data[k][0]) for k in ("SA",*METHODS)}
            all_rows=np.ones(len(test),bool)
            complete=np.array([int(r["fully_observed"])==1 for r in rows])
            retained=np.array([100*int(r["scored"])>=95*int(r["raw"]) for r in rows])
            separate=np.array([r["high_identity"]=="0" for r in rows])
            for rule,keep in (("all",all_rows),("no_ambiguous_families",all_rows&unambiguous),
                              ("at_least_95",retained),("complete",complete),("remove_projected_80",separate),
                              ("combined",retained&separate&unambiguous),
                              ("corroborated_family",all_rows&(pf not in incomplete)&unambiguous),
                              ("lossless_family",all_rows&(pf not in lossy))):
                t=pair_values(test[keep][:,keep])
                forward={}
                reverse={}
                for m in ("SA",*METHODS):
                    search=data[m][3][:,keep]
                    values=nearest(search) if keep.any() else np.empty(0)
                    forward[m]=values[np.isfinite(values)]
                    reverse[m]=nearest(search.T)
                for m in METHODS:
                    a,b=reverse["SA"],reverse[m]
                    common=np.isfinite(a)&np.isfinite(b)
                    records[rule,m].append((t,within["SA"],within[m],int(keep.sum()),
                                            forward["SA"],forward[m],a[common]-b[common]))
        for (rule,m),cells in records.items():
            row=summarize(cells)
            if rule=="all":
                for k,x in zip(METRICS,reference[pf,m],strict=True):
                    same(row[k],x)
            detail.append(dict(pfam=pf,depth_band=family["depth_band"],length_band=family["length_band"],
                               rule=rule,control=m,**row))
    check(len(detail)==120*len(METHODS)*8,"incomplete sensitivity")
    write("family_sensitivity",detail,REPORT)
    results=[]
    for rule in dict.fromkeys(r["rule"] for r in detail):
        for m in METHODS:
            group=[r for r in detail if r["rule"]==rule and r["control"]==m]
            selected=[r for r in group if r["eligible"]]
            ids={r["pfam"] for r in selected}
            before=[r for r in detail if r["rule"]=="all" and r["control"]==m and r["pfam"] in ids]
            row=dict(rule=rule,control=m,families=len(ids),test_rows=sum(r["test_rows"] for r in group),
                     included_rows=sum(r["test_rows"] for r in selected),test_pairs=sum(r["test_pairs"] for r in selected),
                     reverse_valid=sum(r["reverse_valid"] for r in selected))
            for k in METRICS:
                row[k+"_before"]=np.median([r[k] for r in before])
                row[k]=np.median([r[k] for r in selected])
                row[k+"_positive"]=sum(r[k]>1e-9 for r in selected)
            results.append(row)
    write("sensitivity",results,REPORT)
    print("Reproduced all 1,080 primary differences. Wrote",len(results),"comparisons.")


if __name__=="__main__":
    run(Path(sys.argv[1]))

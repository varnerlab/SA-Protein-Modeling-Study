"""Compare locked controls with SA, retaining denominators for each direction of search."""

from collections import Counter, defaultdict
import csv
from pathlib import Path
import sys

import numpy as np

from additional import fixed, MODELS, REPORT
from census import check, digest, OUT, read
from score import N, family_scores, matched, mean_or_na, metrics, nearest, pair_values, view
from summarize import resamples

FRACTIONS=("over80","over90","within_two","coverage","tv")
ENDPOINTS=("error","test_nn","reverse","train_nn","med_output","equal_fold_error",*FRACTIONS)


def write(name,rows,report=REPORT):
    dest=report/(name+".csv")
    with dest.with_suffix(".tmp").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    dest.with_suffix(".tmp").replace(dest)


def load_counts(path,fit):
    width=int(fit["width"])
    with np.load(path,allow_pickle=False) as z:
        ids=[]
        for key,m in (("within",N),("training",int(fit["n"])),("testing",int(fit["held"]))):
            a,b=z[key].astype(int)
            check(a.shape==b.shape==(N,m) and np.all((a<=b)&(b<=width)),path)
            ids.append(np.divide(100.*a,b,out=np.full(a.shape,np.nan),where=5*b>=4*width))
            if key=="training":
                dist=b-a
            if key=="within":
                check(np.array_equal(a,a.T) and np.array_equal(b,b.T) and
                      np.array_equal(a.diagonal(),b.diagonal()) and
                      int(b.trace())+int(z["deleted"])==N*width,path)
        state={k:int(z[k]) for k in ("inserted","extra","deleted")}
        tv,sites=float(z["tv"]),int(z["sites"])
        check(0<=tv<=1 and 0<sites<=width,path)
    return (ids[0],ids[1],dist,ids[2],tv,sites),state


def compare(info,model,mode,complete,cells):
    # Both sides use the same splits for diversity. Other endpoints use every admitted split.
    common=[len(t)>0 and len(a[1])>0 and len(b[1])>0 for t,a,b in cells]
    out=[]
    for side,method in ((1,"SA"),(2,model)):
        records=[]
        reverse=[]
        for ok,cell in zip(common,cells):
            t=cell[0]
            row,within,back=cell[side]
            records.append((t if ok else t[:0],within,row))
            reverse.append(back)
        fam,_=family_scores(info,mode,method,records)
        rev=np.concatenate(reverse) if reverse else np.array([])
        fam.update(control=model,complete=complete,admitted=len(cells),targets=sum(len(c[1][2]) for c in cells),
                   reverse_valid=int(np.isfinite(rev).sum()),reverse=mean_or_na(rev))
        fam["eligible"]*=int(complete==5)
        out.append(fam)
    a,b=out
    paired=dict(**info,control=model,view=mode)
    for k in ("complete","admitted","scored_folds","test_pairs","eligible","draws","targets","reverse_valid"):
        check(a[k]==b[k],(info,k))
        paired[k]=a[k]
    for k in ENDPOINTS:
        paired[k]=(a[k]-b[k])*(100 if k in FRACTIONS else 1) if a[k]!="" and b[k]!="" and a["eligible"] else ""
    return out,paired


def summarize(pairs,models=MODELS):
    rows=[]
    for model in models:
        for mode in ("full","matched"):
            group=[p for p in pairs if p["control"]==model and p["view"]==mode]
            primary=[p for p in group if p["panel"]=="primary"]
            for panel,subset in [("primary",primary),("supplement",[p for p in group if p["panel"]=="supplement"]),
                                 *((d,[p for p in primary if p["depth_band"]==d]) for d in ("20-50","51-100"))]:
                for k in ENDPOINTS:
                    if mode=="matched" and k=="tv":
                        continue
                    usable=[p for p in subset if p[k]!=""]
                    v=np.array([p[k] for p in usable],dtype=float)
                    lo=hi=""
                    cells=Counter((p["depth_band"],p["length_band"]) for p in usable)
                    # Singleton or missing cells cannot quantify variation across the sampling design.
                    if panel!="supplement" and len(cells)==(6 if panel=="primary" else 3) and min(cells.values())>=2:
                        lo,hi=np.percentile(np.median(v[resamples(usable)],axis=1),[2.5,97.5])
                    rows.append(dict(control=model,view=mode,panel=panel,endpoint=k,planned=len(subset),
                                     n=len(v),positive=int(sum(v>1e-10)),negative=int(sum(v< -1e-10)),
                                     tied=int(sum(abs(v)<=1e-10)),median=np.median(v) if len(v) else "",
                                     lower=lo,upper=hi))
    return rows


def main(folder,models=MODELS,report=REPORT,subfolder="additional"):
    fits=fixed()[2]
    parts=defaultdict(list)
    for row in read(OUT/"partitions.csv"):
        parts[row["pfam"],int(row["partition"])].append(row["component"])
    families=[]
    pairs=[]
    log=[]
    scores=[]
    for c in read(OUT/"cohort.csv"):
        pf=c["pfam"]
        info={k:c[k] for k in ("pfam","name","panel","depth_band","length_band")}
        cells=defaultdict(list)
        for j in range(1,6):
            fit,test,_,methods=view(folder,pf,j)
            check(all(fits[pf,j][k]==str(v) for k,v in fit.items()),(pf,j))
            groups=np.array(parts[pf,j])
            check(len(groups)==len(test),(pf,j))
            reference=pair_values(test)
            sa=methods["SA"]
            for model in models:
                path=folder/subfolder/f"{pf}-{j}-{model}.npz"
                status=dict(**info,fold=j,control=model,width=fit["width"],held=fit["held"],
                            completed=int(path.exists()),sha256="",inserted="",extra="",deleted="",
                            matches="",mean_gap="",max_gap="",accepted=0,sa_rows="",control_rows="")
                log.append(status)
                if not path.exists():
                    continue
                other,state=load_counts(path,fit)
                a,b,gaps=matched(sa[1],other[1])
                accepted=len(a)>=75
                status.update(sha256=digest(path),**state,matches=len(a),mean_gap=mean_or_na(gaps),
                              max_gap=max(gaps,default=""),accepted=int(accepted),
                              sa_rows=" ".join(map(str,a+1)),control_rows=" ".join(map(str,b+1)))
                for mode in (("full","matched") if accepted else ("full",)):
                    ix,iy=(a,b) if mode=="matched" else (np.arange(N),np.arange(N))
                    rev=[nearest(data[3][idx].T) for data,idx in ((sa,ix),(other,iy))]
                    shared=np.isfinite(rev[0])&np.isfinite(rev[1])
                    cell=[reference]
                    for m,data,idx,back in (("SA",sa,ix,rev[0]),(model,other,iy,rev[1])):
                        row,within=metrics(m,data,idx,groups)
                        if mode=="matched":
                            row.update(tv="",observed_sites="")
                        back[~shared]=np.nan
                        scores.append(dict(pfam=pf,panel=c["panel"],fold=j,control=model,view=mode,
                                           **row,targets=len(test),reverse_valid=int(shared.sum()),
                                           reverse=mean_or_na(back)))
                        cell.append((row,within,back))
                    cells[model,mode].append(cell)
        for model in models:
            for mode in ("full","matched"):
                f,p=compare(info,model,mode,len(cells[model,"full"]),cells[model,mode])
                families.extend(f)
                pairs.append(p)
    check(len(log)==675*len(models) and len(pairs)==270*len(models),"incomplete follow-up")
    for name,values in (("fits",log),("fold_scores",scores),("family_scores",families),
                        ("paired",pairs),("contrasts",summarize(pairs,models))):
        write(name,values,report)
    print(len(log),"planned fits,",sum(x["completed"] for x in log),"complete")


if __name__=="__main__":
    main(Path(sys.argv[1]))

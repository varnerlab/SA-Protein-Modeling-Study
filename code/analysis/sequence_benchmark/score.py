"""Score cross-fitted anonymous label comparisons, keeping test and training denominators separate."""

from collections import defaultdict
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from census import OUT, check, digest, read, write

METHODS=("SA","consensus_noise","convex","reconstructed","resample","independent")
N=150


def view(folder,pf,fold):
    """Read the native Julia arrays, written in column-major order as two UInt16 counts per pair."""
    prefix=folder/"fits"/f"{pf}-{fold}"
    row,=read(prefix.with_suffix(".fit"))
    n,h,l=map(int,(row["n"],row["held"],row["width"]))
    check(int(row["fold"])==fold and n>=2 and h>0 and l>0,prefix)
    counts=prefix.with_suffix(".counts")
    buffer=np.fromfile(counts,dtype="<u2")
    position=0

    def get(a,b):
        nonlocal position
        end=position+2*a*b
        eq,obs=buffer[position:end].reshape((2,a,b),order="F")
        check((eq<=obs).all() and (obs<=l).all(),str(prefix))
        position=end
        return np.divide(100.*eq,obs,out=np.full((a,b),np.nan),where=5*obs>=4*l),obs-eq
    test=get(h,h)[0]
    natural=get(h,n)[0]
    methods={}
    for stat in read(prefix.with_suffix(".scores")):
        ids=get(N,N)[0]
        tr,dist=get(N,n)
        te=get(N,h)[0]
        check(np.array_equal(ids.T,ids,equal_nan=True),prefix)
        methods[stat["method"]]=(ids,tr,dist,te,float(stat["tv"]),int(stat["positions"]))
    check(tuple(methods)==METHODS and position==len(buffer),prefix)
    row.update(counts_sha256=digest(counts),scores_sha256=digest(prefix.with_suffix(".scores")))
    return row,test,natural,methods


def nearest(ids):
    return np.max(np.where(np.isfinite(ids),ids,-np.inf),axis=1)


def valid(values):
    return values[np.isfinite(values)]


def mean_or_na(values):
    values=valid(values)
    return float(np.mean(values)) if len(values) else ""


def pair_values(ids):
    return valid(ids[np.triu_indices(len(ids),1)])


def matched(a,b,limit=2):
    # One-to-one matching. Every forbidden edge costs more than all legal distances combined.
    left,right=nearest(a),nearest(b)
    with np.errstate(invalid="ignore"):
        gaps=np.abs(left[:,None]-right)
    ok=np.isfinite(gaps)&(gaps<=limit+1e-10)
    order=np.add.outer(np.arange(N),np.arange(N))
    i,j=linear_sum_assignment(np.where(ok,np.round(gaps,11)+order*1e-13,3*N))
    use=ok[i,j]
    return i[use],j[use],gaps[i[use],j[use]]


def metrics(method,values,idx,groups):
    ids,train,dist,test,tv,sites=values
    within=pair_values(ids[np.ix_(idx,idx)])
    tr,te=nearest(train[idx]),nearest(test[idx])
    near=np.any((dist[idx]<=2)&np.isfinite(train[idx]),axis=1)
    # Test-group coverage gives one vote to each group, even when no row has enough overlap.
    coverage=[np.any(test[idx][:,groups==g]>=50) for g in np.unique(groups)]
    base=dict(method=method,draws=len(idx),possible_pairs=len(idx)*(len(idx)-1)//2,
              usable_pairs=len(within),mean_pair=mean_or_na(within),
              train_valid=len(valid(tr)),test_valid=len(valid(te)),train_nn=mean_or_na(tr),test_nn=mean_or_na(te),
              over80=int((tr>80).sum()),over90=int((tr>90).sum()),within_two=int(near.sum()),
              groups=len(coverage),covered=int(sum(coverage)),tv=tv,observed_sites=sites)
    return base,within


def pct(x):
    return np.percentile(x,np.arange(1,100),method="linear")


def family_scores(info,view_name,method,records):
    # Restrict paired distributions to folds that supply both a natural and a model pair.
    common=[(t,x) for t,x,_ in records if len(t) and len(x)]
    test=np.concatenate([t for t,_ in common]) if common else np.array([])
    outputs=np.concatenate([x for _,x in common]) if common else np.array([])
    eligible=len(common)>=3 and len(test)>=10
    err=med_test=med_out=equal_fold=""
    detail=[]
    if len(test):
        a,b=pct(test),pct(outputs)
        err=float(np.mean(np.abs(b-a)))
        med_test=float(a[49])
        med_out=float(b[49])
        equal_fold=np.mean([np.abs(pct(x)-pct(t)).mean() for t,x in common])
        detail=[dict(pfam=info["pfam"],view=view_name,method=method,percentile=k+1,test=a[k],output=b[k])
                for k in range(99)]
    results=[r for _,_,r in records]
    def total(k):
        return sum(r[k] for r in results)
    def weighted(key,denom):
        denominator=total(denom)
        return sum(r[key]*r[denom] for r in results if r[denom])/denominator if denominator else ""
    def ratio(key,denom):
        return total(key)/total(denom) if total(denom) else ""
    row=dict(**info,view=view_name,method=method,scored_folds=len(common),test_pairs=len(test),
             output_pairs=len(outputs),eligible=int(eligible),error=err,equal_fold_error=equal_fold,
             med_test=med_test,med_output=med_out,draws=total("draws"),train_valid=total("train_valid"),
             test_valid=total("test_valid"),train_nn=weighted("train_nn","train_valid"),
             test_nn=weighted("test_nn","test_valid"),over80=ratio("over80","train_valid"),
             over90=ratio("over90","train_valid"),within_two=ratio("within_two","train_valid"),
             coverage=ratio("covered","groups"),
             tv=weighted("tv","observed_sites") if view_name=="full" else "")
    return row,detail


def main(folder):
    parts=defaultdict(list)
    for r in read(OUT/"partitions.csv"):
        parts[r["pfam"]].append(r)
    fits,all_scores,per_family,distributions,matchlog=[],[],[],[],[]
    for c in read(OUT/"cohort.csv"):
        pf=c["pfam"]
        info={k:c[k] for k in ("pfam","panel","depth_band","length_band","name","depth","median_length")}
        results=defaultdict(list)
        natural_sum=natural_valid=0
        for fold in range(1,6):
            fit,test,natural,methods=view(folder,pf,fold)
            groups=np.array([r["component"] for r in parts[pf] if int(r["partition"])==fold])
            check(len(groups)==len(test),pf)
            reference=pair_values(test)
            distance=valid(nearest(natural))
            natural_sum+=float(distance.sum())
            natural_valid+=len(distance)
            fits.append(dict(pfam=pf,**fit,distinct_starts=len(set(fit["starts"].split())),
                             test_possible=len(test)*(len(test)-1)//2,test_pairs=len(reference),
                             natural_valid=len(distance),natural_nn=mean_or_na(distance)))
            for method,values in methods.items():
                row,scores=metrics(method,values,np.arange(N),groups)
                all_scores.append(dict(pfam=pf,fold=fold,**row))
                results["full",method].append((reference,scores,row))
            a,b,gaps=matched(methods["SA"][1],methods["consensus_noise"][1])
            matchlog.append(dict(pfam=pf,fold=fold,matches=len(a),mean_gap=mean_or_na(gaps),
                                 max_gap=max(gaps,default=""),accepted=int(len(a)>=75),
                                 sa_rows=" ".join(map(str,a+1)),control_rows=" ".join(map(str,b+1))))
            for method,idx in [("SA",a),("consensus_noise",b)]:
                if len(a)<75:
                    idx=np.array([],dtype=int)
                row,scores=metrics(method,methods[method],idx,groups)
                if len(idx)==0:
                    row["groups"]=0
                results["matched",method].append((reference,scores,row))
        info.update(natural_valid=natural_valid,natural_nn=natural_sum/natural_valid if natural_valid else "")
        for (v,m),records in results.items():
            summary,dist=family_scores(info,v,m,records)
            per_family.append(summary)
            distributions.extend(dist)
    check(len(fits)==675 and len(all_scores)==4050 and len(per_family)==1080,"missing folds")
    for name,table in [("fits",fits),("fold_scores",all_scores),("family_scores",per_family),
                       ("matches",matchlog),("percentiles",distributions)]:
        write(name,table)
    print(len(fits),"fits and",len(all_scores),"method-fold scores.")


if __name__=="__main__":
    main(Path(sys.argv[1]))

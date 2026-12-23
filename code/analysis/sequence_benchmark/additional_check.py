"""Reconstruct paired statistics and verify that every archived control count repeats."""

from collections import defaultdict
from pathlib import Path
import sys

import numpy as np
from scipy.sparse.csgraph import minimum_spanning_tree

from additional import associations, edges, MODELS, pair_counts, REPORT, split_inputs, tree
from census import OUT, check, digest, read
from verify import identity, integers, interpolated, maximum, same, upper


def test_categories():
    # Verify joint probabilities, maximum spanning weight, and conditional support on a small table.
    x=np.array([[0,2,2,3],[0,2,2,1],[1,1,1,2],[1,0,1,2],[3,0,3,3],[3,0,3,1]],np.uint8)
    mi=associations(x)
    for i,col in enumerate(x.T):
        for j,other in enumerate(x.T):
            value=0.
            for a,b in set(zip(col,other)):
                p=np.mean((col==a)&(other==b))
                value+=p*np.log(p/np.mean(col==a)/np.mean(other==b))
            same(mi[i,j],value)
    links=edges(mi)
    same(sum(mi[i,j] for i,j in links),-minimum_spanning_tree(-mi).sum())
    y=tree(x)[0]
    for i,j in links:
        check(set(zip(y[:,i],y[:,j]))<=set(zip(x[:,i],x[:,j])),(i,j))
    for i,row in enumerate(x):
        for j,other in enumerate(x):
            kept=[int(a==b) for a,b in zip(row,other) if a and b]
            check(tuple(pair_counts(x,x)[:,i,j])==(sum(kept),len(kept)),(i,j))


def score(values):
    return np.mean(values) if len(values) else None


def verify(folder,repeat,models=MODELS,report=REPORT,subfolder="additional"):
    test_categories()
    fits={(r["pfam"],int(r["fold"]),r["control"]):r for r in read(report/"fits.csv")}
    original={r["pfam"]:r for r in read(OUT/"family_scores.csv") if r["view"]=="full" and r["method"]=="SA"}
    summaries={(r["pfam"],r["control"],r["view"],r["method"]):r for r in read(report/"family_scores.csv")}
    pairs={(r["pfam"],r["control"],r["view"]):r for r in read(report/"paired.csv")}
    check(len(fits)==675*len(models) and len(pairs)==270*len(models)
          and len(summaries)==540*len(models),"row counts")
    matched=0
    for pf in original:
        state=defaultdict(lambda:defaultdict(list))
        for j in range(1,6):
            train,test=split_inputs(folder,pf,j)
            width=test.shape[1]
            # Recover natural and SA records by offsets in the original binary file.
            n,h=len(train),len(test)
            source=np.fromfile(folder/"fits"/f"{pf}-{j}.counts",dtype="<u2").reshape(-1,2)
            start=h*(h+n)
            held=upper(identity(source[:h*h].reshape(h,h,2),width))
            def block(offset,k):
                return identity(source[offset:offset+150*k].reshape(k,150,2).transpose(1,0,2),width)
            sa=[block(start,150),block(start+150**2,n),block(start+150*(150+n),h)]
            for control in models:
                row=fits[pf,j,control]
                rel=Path(subfolder)/f"{pf}-{j}-{control}.npz"
                check(digest(folder/rel)==row["sha256"]==digest(repeat/rel),rel)
                with np.load(folder/rel) as z:
                    other=[identity(np.moveaxis(z[k],0,-1),width) for k in ("within","training","testing")]
                a,b=[integers(row[k]) for k in ("sa_rows","control_rows")]
                check(len(set(a))==len(a)==len(b)==len(set(b))==int(row["matches"]),rel)
                check(int(row["accepted"])==(len(a)>=75),rel)
                if a:
                    gaps=abs(maximum(sa[1])[a]-maximum(other[1])[b])
                    check(max(gaps)<=2+1e-10,rel)
                    same(max(gaps),row["max_gap"])
                    same(np.mean(gaps),row["mean_gap"])
                matched+=len(a) if len(a)>=75 else 0
                for mode,ix,iy in (("full",np.arange(150),np.arange(150)),("matched",a,b)):
                    if len(ix)<75:
                        continue
                    d=state[control,mode]
                    domains=[maximum(data[2][idx].T) for data,idx in ((sa,ix),(other,iy))]
                    valid=np.isfinite(domains).all(axis=0)
                    outputs=[upper(data[0][np.ix_(idx,idx)]) for data,idx in ((sa,ix),(other,iy))]
                    common=len(held) and all(map(len,outputs))
                    if common:
                        d["natural"].append(held)
                    for side,(method,idx,data) in enumerate((("SA",ix,sa),(control,iy,other))):
                        if common:
                            d[method,"within"].append(outputs[side])
                        d[method,"reverse"].extend(domains[side][valid])
                        for k,matrix in zip(("train_nn","test_nn"),data[1:]):
                            near=maximum(matrix[idx])
                            d[method,k].extend(near[np.isfinite(near)])
        for control in models:
            for mode in ("full","matched"):
                d=state[control,mode]
                row=pairs[pf,control,mode]
                size=sum(map(len,d["natural"]))
                ok=size>=10 and len(d["natural"])>=3
                check(int(row["test_pairs"])==size and int(row["eligible"])==ok,(pf,control,mode))
                if not ok:
                    continue
                curve=interpolated(np.concatenate(d["natural"]))
                for method in ("SA",control):
                    r=summaries[pf,control,mode,method]
                    same(r["error"],np.mean(abs(curve-interpolated(np.concatenate(d[method,"within"])))))
                    for k in ("test_nn","train_nn","reverse"):
                        v=score(d[method,k])
                        if v is None:
                            check(r[k]=="",(pf,k))
                        else:
                            same(v,r[k])
                    if mode=="full" and method=="SA" and size==int(original[pf]["test_pairs"]):
                        for k in ("error","test_nn","train_nn","coverage","tv"):
                            same(original[pf][k],r[k])
                for k in ("error","test_nn","train_nn","reverse","coverage"):
                    a,b=(summaries[pf,control,mode,m][k] for m in ("SA",control))
                    if a and b:
                        same(row[k],(float(a)-float(b))*(100 if k=="coverage" else 1))
    print(len(fits),"identical replay files,",matched,"accepted matches,",len(pairs),"eligibility checks passed")


if __name__=="__main__":
    verify(Path(sys.argv[1]),Path(sys.argv[2]))

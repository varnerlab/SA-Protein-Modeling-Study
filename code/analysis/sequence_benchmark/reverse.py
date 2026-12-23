"""Exploratory reverse search and tighter matching on the same paired identity records."""

from collections import defaultdict
from pathlib import Path
import sys

from census import OUT, read, check, write
from score import matched, view, nearest, pair_values, pct, N
import numpy as np


def main(folder):
    planned={(r["pfam"],r["view"],r["method"]):r for r in read(OUT/"family_scores.csv")}
    result=[]
    for family in read(OUT/"cohort.csv"):
        pf=family["pfam"]
        parts=defaultdict(list)
        for fold in range(1,6):
            _,test,_,methods=view(folder,pf,fold)
            reference=pair_values(test)
            sa,cn=methods["SA"],methods["consensus_noise"]
            for label,limit in (("full",None),("matched",2),("tight",1)):
                if limit:
                    a,b,_=matched(sa[1],cn[1],limit)
                    if len(a)<75:
                        continue
                else:
                    a=b=np.arange(N)
                values=[]
                for data,idx in ((sa,a),(cn,b)):
                    within,training,_,held_out,_,_=data
                    check(held_out.shape==(N,len(test)),(pf,fold))
                    values.append((pair_values(within[np.ix_(idx,idx)]),nearest(held_out[idx]),
                                   nearest(held_out[idx].T),nearest(training[idx])))
                parts[label].append((reference,*values))
        for label in ("full","matched","tight"):
            cells=parts[label]
            usable=[r for r in cells if len(r[0]) and len(r[1][0]) and len(r[2][0])]
            n=sum(len(r[0]) for r in usable)
            row=dict(pfam=pf,view=label,eligible=int(n>=10 and len(usable)>=3),folds=len(cells),
                     test_pairs=n,targets=sum(len(c[1][2]) for c in cells),draws=sum(len(c[1][1]) for c in cells))
            check(row["targets"]<=int(family["depth"]) and
                  (label!="full" or row["targets"]==int(family["depth"])),(pf,label))
            for side,prop in [(1,"forward"),(2,"reverse"),(3,"training")]:
                x,y=([np.concatenate([c[i][side] for c in cells]) for i in (1,2)]
                     if cells else [np.array([]),np.array([])])
                good=np.isfinite(x)&np.isfinite(y)
                check(all(np.all((v[good]>=0)&(v[good]<=100)) for v in (x,y)),(pf,prop))
                row[prop+"_common"]=int(good.sum())
                for key,values in (("sa",x),("cn",y)):
                    row[prop+"_"+key]=np.mean(values[good]) if good.any() else ""
                row[prop+"_delta"]=np.mean(x[good]-y[good]) if good.any() else ""
            for i,m,key in [(1,"SA","sa"),(2,"consensus_noise","cn")]:
                score=""
                if n:
                    natural=pct(np.concatenate([c[0] for c in usable]))
                    modeled=pct(np.concatenate([c[i][0] for c in usable]))
                    score=float(abs(modeled-natural).mean())
                row["error_"+key]=score
                if label!="tight":
                    base=planned[pf,label,m]
                    check(int(base["eligible"])==row["eligible"],(pf,label,m))
                    if row["eligible"]:
                        check(np.isclose(score,float(base["error"])),(pf,m,score))
                        if row["forward_common"]==int(base["test_valid"]):
                            check(np.isclose(row["forward_"+key],float(base["test_nn"])),(pf,m))
            result.append(row)
    write("direction",result)
    print("Summarized",len(result),"family and matching combinations.")


if __name__=="__main__":
    main(Path(sys.argv[1]))

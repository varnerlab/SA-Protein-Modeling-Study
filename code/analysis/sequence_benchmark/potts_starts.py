"""Exploratory paired comparison of final statistics with each Potts chain's starting row."""

from pathlib import Path
import sys
import numpy as np

from additional import pair_counts
from potts import OUT, REPORT, check, read, split_inputs
from potts_validate import write
from verify import identity, interpolated, maximum, same, upper


def paired(left,right):
    valid=np.isfinite(left)&np.isfinite(right)
    return left[valid],right[valid]


def error(x,target):
    return np.mean(abs(interpolated(np.concatenate(x))-target))


def compare(folder):
    final={r["pfam"]:r for r in read(REPORT/"family_scores.csv") if r["method"]=="potts" and r["view"]=="full"}
    rows=[]
    for c in read(OUT/"cohort.csv"):
        pf=c["pfam"]
        obs=[]
        pairs=[[],[]]
        forward=[[],[]]
        reverse=[[],[]]
        for j in range(1,6):
            tr,te=split_inputs(folder,pf,j)
            width=te.shape[1]
            def ids(counts):
                return identity(np.moveaxis(counts,0,-1),width)
            test=upper(ids(pair_counts(te,te)))
            with np.load(folder/"potts"/f"{pf}-{j}-potts.npz") as z:
                initial=tr[z["starts"]]
                within=[upper(ids(pair_counts(initial,initial))),upper(ids(z["within"]))]
                search=[ids(pair_counts(initial,te)),ids(z["testing"])]
            if len(test) and all(map(len,within)):
                obs.append(test)
                for i in (0,1):
                    pairs[i].append(within[i])
            for side,store in ((search,forward),([x.T for x in search],reverse)):
                valid=paired(*map(maximum,side))
                for i in (0,1):
                    store[i].extend(valid[i])
        count=sum(map(len,obs))
        check(len(obs)>=3 and count>=10 and len(forward[0]) and len(reverse[0]),pf)
        target=interpolated(np.concatenate(obs))
        r={k:c[k] for k in ("pfam","panel","depth_band","length_band")}
        r.update(folds=len(obs),test_pairs=count,chains=len(forward[0]),domains=len(reverse[0]))
        for field,values in (("error",[error(x,target) for x in pairs]),
                             ("forward",list(map(np.mean,forward))),("reverse",list(map(np.mean,reverse)))):
            r[field+"_initial"],r[field+"_final"]=values
            r[field+"_delta"]=values[1]-values[0]
        check(int(final[pf]["test_pairs"])==count,pf)
        same(r["error_final"],final[pf]["error"])
        rows.append(r)
    write("start_check",rows)
    summaries=[]
    for group in ("primary","short","medium","long","supplement"):
        data=[r for r in rows if r["panel"]==group or (r["panel"]=="primary" and r["length_band"]==group)]
        info=dict(group=group,families=len(data),chains=sum(r["chains"] for r in data),
                  domains=sum(r["domains"] for r in data))
        for field in ("error","forward","reverse"):
            v=np.array([r[field+"_delta"] for r in data])
            info[field+"_delta"]=float(np.median(v))
            info[field+"_positive"]=int((v>1e-10).sum())
            info[field+"_negative"]=int((v< -1e-10).sum())
        summaries.append(info)
    write("start_summary",summaries)


if __name__=="__main__":
    compare(Path(sys.argv[1]))

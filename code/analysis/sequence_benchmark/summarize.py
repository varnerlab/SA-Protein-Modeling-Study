"""Report paired family contrasts and resample families within the six design cells."""

from collections import defaultdict
import numpy as np

from census import OUT, read, write, check
from score import METHODS

REPS=10000
SEED=20261222


def paired(families,stats,direction):
    rows=[]
    for f in families.values():
        pf=f["pfam"]
        for view in ("full","matched","tight"):
            record=direction[pf,view]
            if not int(record["eligible"]):
                continue
            r={k:f[k] for k in ("pfam","name","panel","depth_band","length_band","duf","membrane","disorder")}
            r.update(high_gap=int(float(f["raw_gap_fraction"])>=.3),view=view,
                     sa_error=float(record["error_sa"]),cn_error=float(record["error_cn"]),
                     error_advantage=float(record["error_cn"])-float(record["error_sa"]),
                     output_to_test=float(record["forward_delta"]),test_to_output=float(record["reverse_delta"]),
                     output_to_train=float(record["training_delta"]),test_pairs=int(record["test_pairs"]),
                     test_domains=int(record["reverse_common"]),draws=int(record["draws"]))
            for field in ("tv","coverage","train_nn","test_nn","equal_fold_error","med_output","over80","over90","within_two"):
                value=""
                if view!="tight":
                    a,b=[stats[pf,view,m][field] for m in ("SA","consensus_noise")]
                    if a and b:
                        delta=float(a)-float(b)
                        if field in ("tv","coverage","over80","over90","within_two"):
                            delta*=100
                        value=-delta if field in ("tv","equal_fold_error") else delta
                r[field+"_difference"]=value
            rows.append(r)
    return rows


def strata(key,subset):
    for label in dict.fromkeys(x[key] for x in subset):
        yield label,[x for x in subset if x[key]==label]


def groups(rows):
    primary=[r for r in rows if r["panel"]=="primary"]
    yield "primary",primary
    yield "supplement",[r for r in rows if r["panel"]=="supplement"]
    for key in ("depth_band","length_band","high_gap"):
        for label,values in strata(key,primary):
            yield key+"_"+str(label),values
    for field in ("duf","membrane","disorder"):
        yield field+"_all_panels",[r for r in rows if int(r[field])]
    yield "at_least_30_pairs",[r for r in primary if r["test_pairs"]>=30]
    for d,subset in strata("depth_band",primary):
        for l,cell in strata("length_band",subset):
            yield d+"_"+l,cell
            yield "omit_"+d+"_"+l,[r for r in primary if r not in cell]


def resamples(group):
    # Use the same selected families across endpoints in a given analysis.
    rng=np.random.default_rng(SEED)
    indices=defaultdict(list)
    for i,r in enumerate(group):
        indices[r["depth_band"],r["length_band"]].append(i)
    return np.column_stack([rng.choice(ix,size=(REPS,len(ix))) for _,ix in sorted(indices.items())])


def contrasts(rows):
    output=[]
    for view,data in strata("view",rows):
        for name,values in groups(data):
            if not values:
                continue
            # A one-family descriptive subgroup has no estimate of between-family variation.
            indices=resamples(values) if name=="primary" or name.startswith(("depth_band","length_band")) else None
            for field in ["error_advantage","output_to_test","test_to_output","output_to_train",
                          "tv_difference","coverage_difference","equal_fold_error_difference",
                          "med_output_difference","over80_difference","over90_difference","within_two_difference"]:
                v=np.array([r[field] for r in values if r[field]!=""])
                if not len(v):
                    continue
                check(np.isfinite(v).all(),(name,field))
                lo=hi=""
                if indices is not None and len(v)==len(values):
                    lo,hi=np.percentile(np.median(v[indices],axis=1),[2.5,97.5])
                output.append(dict(view=view,subset=name,measure=field,n=len(v),positive=int((v>1e-10).sum()),
                                   ties=int((abs(v)<=1e-10).sum()),negative=int((v< -1e-10).sum()),
                                   median=np.median(v),q25=np.percentile(v,25),q75=np.percentile(v,75),
                                   low=lo,high=hi))
    return output


def main():
    families={r["pfam"]:r for r in read(OUT/"cohort.csv")}
    stats={(r["pfam"],r["view"],r["method"]):r for r in read(OUT/"family_scores.csv")}
    sides={(r["pfam"],r["view"]):r for r in read(OUT/"direction.csv")}
    data=paired(families,stats,sides)
    write("paired",data)
    results=contrasts(data)
    write("contrasts",results)
    table=[]
    for panel in ("primary","supplement"):
        for method in METHODS:
            rows=[r for r in stats.values() if r["method"]==method and r["panel"]==panel
                  and r["view"]=="full" and r["eligible"]=="1"]
            row=dict(panel=panel,method=method,n=len(rows))
            for k in ("error","med_test","med_output","train_nn","natural_nn","test_nn","coverage",
                      "tv","over80","over90","within_two"):
                row[k]=np.median([float(r[k]) for r in rows if r[k]!=""])
            for k in ("train_valid","test_valid","draws"):
                row[k]=sum(int(r[k]) for r in rows)
            table.append(row)
    write("method_summary",table)
    for r in results:
        if r["subset"]=="primary" and r["measure"] in ("error_advantage","output_to_test","test_to_output","output_to_train"):
            print(r["view"],r["measure"],r["n"],r["positive"],r["ties"],r["negative"],
                  *(round(r[k],3) for k in ("median","low","high")))


if __name__=="__main__":
    main()

"""Check source intervals, category encodings, and losses from training-only projection."""

from collections import Counter, defaultdict
import hashlib
import random
import re
import sys
from pathlib import Path

import numpy as np

from additional import fixed
from additional_scores import write
from census import LETTER, OUT, check, digest, families, parse, read
from score import nearest, view
from verify import integers

REPORT=OUT/"integrity"


def validate(pf,source,cohort,rows,folder,dims):
    # Validate the versioned accession, range, row hash and exact deterministic column permutation.
    data=parse(source)
    meta=re.findall(r"(?m)^#=GS\s+(\S+)\s+AC\s+(\S+)",source)
    ids=dict(meta)
    check(len(ids)==len(meta)==len(data)==int(cohort["depth"])==int(dims["rows"]),pf)
    check(len(set(r["name"] for r in rows))==len(rows) and set(ids)=={r["name"] for r in rows},pf)
    labels=Path("inputs")/(pf+".bin")
    check(digest(folder/labels)==dims["hash"],pf)
    width=int(dims["width"])
    check(width==int(cohort["width"]),pf)
    x=np.fromfile(folder/labels,dtype=np.uint8).reshape((len(data),width),order="F")
    unknown=[]
    intact_hashes=[]
    for i,((name,ac,seq),r) in enumerate(zip(data,rows,strict=True),1):
        location=(pf,i)
        check((i,name,ac)==(int(r["index"]),r["name"],r["source"]),location)
        check(ids[name].split(".")[0]==ac and bool(ac),location)
        lo,hi=map(int,name.rsplit("/",1)[1].split("-"))
        check(0<lo<=hi and len(seq)==width,location)
        check(hashlib.sha256(seq.encode()).hexdigest()==r["aligned_sha256"],location)
        letters=seq.translate(str.maketrans("","",".-~"))
        check(len(letters)==hi-lo+1==int(r["length"]),location)
        intact_hashes.append(hashlib.sha256(letters.encode()).hexdigest())
        chars="".join(sorted(c for c in letters if c not in LETTER))
        check(set(chars)<=set("BJOUXZ"),location)
        unknown.append(chars)
    check(sum(map(bool,unknown))==int(cohort["ambiguous_rows"]),pf)
    rng=random.Random("site-labels-v1|"+pf)
    for j,col in enumerate(zip(*(r[2] for r in data),strict=True)):
        lookup=dict(zip(LETTER,rng.sample(range(1,21),20)))
        check(all(label==lookup.get(c,0 if c in ".-~" else 21) for c,label in zip(col,x[:,j])),(pf,j))
    return x,unknown,intact_hashes


def audit(folder):
    dims,parts,fits=fixed()
    cohort={r["pfam"]:r for r in read(OUT/"cohort.csv")}
    rows=defaultdict(list)
    for r in read(OUT/"partitions.csv"):
        rows[r["pfam"]].append(r)
    found=set()
    held=[]
    train=[]
    occurrences=[]
    for pf,head,source,key in families(cohort):
        c=cohort[pf]
        check(pf not in found and key==c["sha256"] and head["AC"]==c["version"] and head["SQ"]==c["depth"],pf)
        found.add(pf)
        x,unknown,intact_hashes=validate(pf,source,c,rows[pf],folder,dims[pf])
        lengths=np.count_nonzero(x,axis=1)
        for fold in range(1,6):
            fit=fits[pf,fold]
            record,test,natural,_=view(folder,pf,fold)
            check(all(str(v)==fit[k] for k,v in record.items()),(pf,fold))
            columns=integers(fit["columns"])
            kept=integers(fit["kept"])
            tr=np.flatnonzero(np.array(parts[pf])!=fold)
            te=np.flatnonzero(np.array(parts[pf])==fold)
            check(np.array_equal(columns,np.flatnonzero(2*(x[tr]==0).sum(0)<=len(tr))),(pf,fold))
            z=x[:,columns]
            check(np.array_equal(kept,tr[10*(z[tr]==0).sum(1)<=3*len(columns)]),(pf,fold))
            removed=lengths-np.count_nonzero(z,axis=1)
            ambiguous=(z==21).sum(1)
            projected=np.where(z==21,0,z)
            observed=np.count_nonzero(projected,axis=1)
            check(np.array_equal(removed+ambiguous+observed,lengths) and (observed[kept]>0).all(),pf)
            check((observed[te]>0).all(),(pf,"empty held-out row"))
            best=nearest(natural)
            pairs=np.isfinite(test)
            np.fill_diagonal(pairs,False)
            # Preserve intact rows separately from the filtered view, even for completely excluded training rows.
            base=dict(pfam=pf,panel=c["panel"],fold=fold,width=len(columns))
            equal=np.all(projected[te,None,:]==projected[None,kept,:],axis=2)
            check(not equal.any(),(pf,fold,"exact match across projected split"))
            # A repeated row can already be present before filtering. Count any new collisions separately.
            by_projection=defaultdict(set)
            for k in kept:
                by_projection[projected[k].tobytes()].add(rows[pf][k]["aligned_sha256"])
            new_duplicates=sum(len(hashes)-1 for hashes in by_projection.values())
            for ix,i in enumerate(te):
                r=rows[pf][i]
                held.append(dict(**base,index=i+1,name=r["name"],raw=lengths[i],removed=removed[i],
                                 raw_ambiguous=unknown[i],retained_ambiguous=ambiguous[i],scored=observed[i],
                                 fully_observed=int(observed[i]==lengths[i]),retained_fraction=observed[i]/lengths[i],
                                 raw_ungapped_sha256=intact_hashes[i],passes_width=int(5*observed[i]>=4*len(columns)),
                                 natural_neighbors=int(pairs[ix].sum()),train_comparisons=int(np.isfinite(natural[ix]).sum()),
                                 nearest_train=best[ix] if np.isfinite(best[ix]) else "",
                                 high_identity=int(best[ix]>=80)))
            raw_counts=[lengths[i] for i in kept]
            for i in tr:
                occurrences.append(dict(pfam=pf,fold=fold,index=i+1,kept=int(i in kept),raw=lengths[i],
                                        removed_by_columns=removed[i],retained_ambiguous=ambiguous[i],
                                        observed_after_mask=observed[i]))
            train.append(dict(**base,pool=len(tr),kept=len(kept),excluded=len(tr)-len(kept),
                              shortened=int((removed[kept]>0).sum()),ambiguous_rows=int((ambiguous[kept]>0).sum()),
                              intact=int((observed[kept]==lengths[kept]).sum()),
                              raw_residues=sum(raw_counts),removed=removed[kept].sum(),
                              retained_ambiguous=ambiguous[kept].sum(),scored=observed[kept].sum(),
                              projected_duplicates=len(kept)-len(by_projection),new_duplicates=new_duplicates))
    check(found==set(cohort) and len(train)==675 and len(held)==len({(r["pfam"],r["index"]) for r in held})==7019,
          "incomplete row audit")
    check(len(occurrences)==4*len(held),"four training assignments per interval")
    for name,table in (("held",held),("training",train),("training_rows",occurrences)):
        write(name,table,REPORT)
    for panel in ("primary","supplement"):
        h=[r for r in held if r["panel"]==panel]
        t=[r for r in train if r["panel"]==panel]
        print(panel,len(h),"rows",sum(r["removed"]>0 for r in h),"shortened",
              sum(r["fully_observed"] for r in h),"fully observed",Counter(r["raw_ambiguous"] for r in h))
        print({k:sum(r[k] for r in t) for k in ("pool","kept","excluded","shortened","intact","projected_duplicates")})


if __name__=="__main__":
    audit(Path(sys.argv[1]))

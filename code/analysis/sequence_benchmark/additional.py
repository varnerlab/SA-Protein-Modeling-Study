"""Fit three categorical controls on the locked, relabeled benchmark and retain pair counts only."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from census import LETTER, OUT, check, digest, read
from prepare import LOCK
from score import N

REPORT=OUT/"comparators"
MODELS=("profile","add_one","tree")
SITES=20
SEED=42


@lru_cache(None)
def fixed():
    checks=dict(LOCK,**{"fits.csv":"7a916e6ab621df6b8484ca0ceeed19384bbca7a81967616f1df02a35118a150f",
                         "coded_inputs.csv":"e9737bc2a1f307cdb7228601b4b6b628ab807a64b2cceb52b97842351f76ed54"})
    for name,expected in checks.items():
        check(digest(OUT/name)==expected,name)
    folds=defaultdict(list)
    for r in read(OUT/"partitions.csv"):
        folds[r["pfam"]].append(int(r["partition"]))
    dims={r["pfam"]:r for r in read(OUT/"coded_inputs.csv")}
    fits={(r["pfam"],int(r["fold"])):r for r in read(OUT/"fits.csv")}
    check(len(fits)==675 and len(dims)==135,"unlocked cohort")
    return dims,folds,fits


def split_inputs(folder,pf,j):
    dims,folds,fits=fixed()
    row=dims[pf]
    path=folder/"inputs"/(pf+".bin")
    check(digest(path)==row["hash"],pf)
    raw=np.fromfile(path,dtype=np.uint8).reshape((int(row["rows"]),int(row["width"])),order="F")
    fit=fits[pf,j]
    cols=np.array(fit["columns"].split(),int)-1
    train=np.array(fit["kept"].split(),int)-1
    test=np.flatnonzero(np.array(folds[pf])==j)
    check(not np.intersect1d(train,test).size and len(test)==int(fit["held"]),(pf,j))
    x=raw[:,cols].copy()
    x[x>SITES]=0
    return x[train],x[test]


def profile(train,prior):
    # The letters are placeholders for independent site labels. Size and prior choices are label symmetric.
    width=train.shape[1]
    labels=np.frombuffer(("-"+LETTER).encode(),dtype="S1")
    sto=b"# STOCKHOLM 1.0\n"+b"".join(b"row%d "%i+labels[row].tobytes()+b"\n" for i,row in enumerate(train))
    sto+=b"#=GC RF "+b"x"*width+b"\n//\n"
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/"case.sto"
        path.write_bytes(sto)
        model=path.with_suffix(".hmm")
        b=subprocess.run(["hmmbuild","--cpu","1","--amino","--hand","--wpb","--enone",prior,
                          "--seed",str(SEED),model,path],capture_output=True,timeout=60)
        check(b.returncode==0,b.stderr.decode()[:300])
        trace=subprocess.check_output(["hmmemit","-a","--seed",str(SEED),"-N",str(N),model],timeout=60)
    # Stockholm blocks may wrap. Join by identifier, then select only the annotated match states.
    rf=b""
    rows=defaultdict(bytes)
    for line in trace.splitlines():
        fields=line.split()
        if line.startswith(b"#=GC RF"):
            rf+=fields[-1]
        elif fields and not line.startswith((b"#",b"//")):
            rows[fields[0]]+=fields[1]
    mask=np.frombuffer(rf,dtype="S1")==b"x"
    check(len(rows)==N and mask.sum()==width and all(len(x)==len(rf) for x in rows.values()),"state alignment")
    code=np.full(256,255,dtype=np.uint8)
    code[list(b"-.")]=0
    code[list(LETTER.encode())]=np.arange(1,SITES+1)
    matrix=code[np.frombuffer(b"".join(rows.values()).upper(),dtype=np.uint8).reshape(N,-1)]
    check(matrix.max()<=SITES,"unexpected emitted category")
    return matrix[:,mask],int((matrix[:,~mask]>0).sum()),int((~mask).sum())


def associations(x):
    # Empirical mutual information on a categorical table, including the missing category.
    n,width=x.shape
    q=SITES+1
    mass=np.arange(n+1,dtype=float)
    mass[1:]*=np.log(mass[1:])
    joint=np.zeros((width,width))
    encoded=x.astype(np.int32)
    for i in range(width):
        other=width-i
        index=encoded[:,i:]*q+encoded[:,i,None]+np.arange(other,dtype=np.int32)*(q*q)
        counts=np.bincount(index.ravel(),minlength=other*q*q).reshape(other,-1)
        joint[i,i:]=mass[counts].sum(1)
        joint[i:,i]=joint[i,i:]
    single=np.diag(joint)
    return np.round((joint+mass[n]-single[:,None]-single[None,:])/n,12)


def edges(mi):
    # Prim's algorithm roots the tree at the first column. Earlier columns resolve ties.
    parent=np.zeros(len(mi),dtype=int)
    best=mi[0].copy()
    best[0]=-np.inf
    order=[]
    for _ in range(1,len(mi)):
        child=int(np.argmax(best))
        order.append((int(parent[child]),child))
        best[child]=-np.inf
        update=(mi[child]>best)&np.isfinite(best)
        parent[update]=child
        best[update]=mi[child,update]
    return order


def tree(train):
    # Conditional resampling on the empirical dependence tree uses only observed labels.
    rng=np.random.default_rng(SEED)
    draws=np.zeros((N,train.shape[1]),dtype=np.uint8)
    draws[:,0]=rng.choice(train[:,0],size=N)
    for parent,child in edges(associations(train)):
        for k in np.unique(draws[:,parent]):
            mask=draws[:,parent]==k
            pool=train[train[:,parent]==k,child]
            draws[mask,child]=rng.choice(pool,size=mask.sum())
    return draws,0,0


def pair_counts(a,b):
    # A zero label does not count as either an observation or an agreement.
    observed=(a!=0).astype(np.uint16) @ (b!=0).astype(np.uint16).T
    matched=np.empty_like(observed)
    for start in range(0,len(a),32):
        block=a[start:start+32,None,:]
        matched[start:start+32]=np.count_nonzero((block==b)&(block!=0),axis=2)
    check(np.all(matched<=observed),"invalid pairs")
    return np.stack((matched,observed))


def site_error(x,held):
    def frequencies(rows):
        counts=np.array([(rows==k).sum(axis=0) for k in range(1,SITES+1)])
        size=counts.sum(axis=0)
        return counts/np.maximum(size,1),size>0
    a,seen=frequencies(x)
    b,available=frequencies(held)
    keep=seen&available
    check(keep.any(),"no comparable sites")
    return float(abs(a[:,keep]-b[:,keep]).sum(axis=0).mean()/2),int(keep.sum())


def job(args):
    folder,pf,fold=args
    train,held=split_inputs(folder,pf,fold)
    dest=folder/"additional"
    errors=[]
    for method in MODELS:
        prefix=dest/f"{pf}-{fold}-{method}"
        if prefix.with_suffix(".npz").is_file():
            continue
        try:
            if method=="tree":
                x,inserted,extra=tree(train)
            else:
                x,inserted,extra=profile(train,"--pnone" if method=="profile" else "--plaplace")
            check(x.shape==(N,train.shape[1]),"shape")
            tv,sites=site_error(x,held)
            with prefix.with_suffix(".tmp").open("wb") as stream:
                np.savez_compressed(stream,within=pair_counts(x,x),training=pair_counts(x,train),
                                    testing=pair_counts(x,held),tv=tv,sites=sites,inserted=inserted,
                                    extra=extra,deleted=int((x==0).sum()))
            prefix.with_suffix(".tmp").replace(prefix.with_suffix(".npz"))
        except Exception as err:
            errors.append(dict(pfam=pf,fold=fold,method=method,reason=str(err)[:350]))
    return errors


def main(folder,workers,limit):
    target=folder/"additional"
    target.mkdir(exist_ok=True)
    jobs=[(folder,pf,fold) for pf,fold in fixed()[2]][:limit]
    errors=[]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for n,failed in enumerate(pool.map(job,jobs,chunksize=2),1):
            errors.extend(failed)
            if n%100==0 or n==len(jobs):
                print(n,"folds,",len(errors),"errors",flush=True)
    (target/"errors.json").write_text(json.dumps(errors,indent=2)+"\n")
    if errors:
        print(errors[:2])


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--limit",type=int)
    args=parser.parse_args()
    main(args.folder,args.workers,args.limit)

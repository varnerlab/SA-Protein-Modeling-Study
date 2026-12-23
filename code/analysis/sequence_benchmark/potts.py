"""Replay the archived statistical comparison only on locked, site-relabeled inputs."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import ctypes as ct
from functools import lru_cache
import importlib.util
import json
from pathlib import Path
import time

import numpy as np
from scipy.optimize import minimize
from threadpoolctl import threadpool_limits

from additional import fixed, pair_counts, site_error, split_inputs
from census import OUT, ROOT, read, check, digest
from score import N

REPORT=OUT/"potts"
BASE=ROOT/"code/baselines/run_potts_baseline.py"
SOURCE=Path(__file__).with_name("potts_counts.cpp")
Q=21


@lru_cache(None)
def archive():
    check(digest(BASE)=="48e57baf44694f4319a9564d70824da6d38714850255e2316de89f0ba3399aca",BASE)
    spec=importlib.util.spec_from_file_location("archive",BASE)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    check(module.Q==Q and module.LAMBDA_J==module.LAMBDA_H==.01 and
          module.N_GEN==module.N_CHAINS==N and module.GIBBS_SWEEPS==500,"archival settings")
    return module


def panel():
    cells=defaultdict(list)
    for r in read(OUT/"cohort.csv"):
        if r["panel"]=="primary":
            cells[r["depth_band"],r["length_band"]].append(r["pfam"])
    fits=fixed()[2]
    check(len(cells)==6 and all(len(v)==20 for v in cells.values()),"timing cells")
    return [(sorted(v,key=lambda pf:(int(fits[pf,1]["width"]),pf))[9],1) for _,v in sorted(cells.items())]


@lru_cache(None)
def library(folder):
    f=ct.CDLL(str((folder/"potts_counts.dylib").resolve())).fold_counts
    f.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*6+[ct.c_int,ct.c_int]
    f.restype=ct.c_int
    return f


def row_basis(x):
    # The intercept and one-hot predictors have equal penalties. Their Gram matrix is one plus
    # the shared category count excluding the response column. Orthogonal directions have zero fit.
    model=archive()
    weights=model.compute_weights(x)
    n,width=x.shape
    gram=(x[:,None,:]==x[None,:,:]).sum(axis=2)+1
    coeff=np.empty((width,Q,n))
    iterations=[]
    for i,y in enumerate(x.T):
        values,vectors=np.linalg.eigh(gram-(y[:,None]==y[None,:]))
        use=values>1e-10
        check(values.min()>-1e-8 and use.any(),"invalid Gram matrix")
        root=np.sqrt(values[use])
        features=np.ascontiguousarray(vectors[:,use]*root)
        target=np.eye(Q)[y]
        reg=model.LAMBDA_H

        def objective(flat):
            params=flat.reshape(-1,Q)
            eta=features@params
            eta-=eta.max(axis=1,keepdims=True)
            p=np.exp(eta)
            p/=p.sum(axis=1,keepdims=True)
            nll=-(weights@np.log(p[np.arange(n),y]+1e-30))
            grad=features.T@((p-target)*weights[:,None])+reg*params
            return nll+.5*reg*(flat@flat),grad.ravel()

        fit=minimize(objective,np.zeros(Q*len(root)),jac=True,method="L-BFGS-B",
                     options={"maxiter":200,"ftol":1e-6})
        check(fit.success and np.isfinite(fit.fun),(i,fit.message))
        coeff[i]=fit.x.reshape(-1,Q).T@(vectors[:,use]/root).T
        iterations.append(fit.nit)
    return coeff,iterations


def integrate(kernel,x,coeff,draws=N,sweeps=500):
    # Replay the archived random stream in bounded blocks. This function never writes the scratch rows.
    n,width=x.shape
    rng=np.random.default_rng(42)
    train=np.ascontiguousarray(x.T,dtype=np.uint8)
    starts=np.empty(draws,np.int32)
    sample=np.empty((draws,width),np.uint8)
    order=np.empty((min(10,draws),sweeps,width),np.uint16)
    uniforms=np.empty(order.shape)
    for s in range(0,draws,len(order)):
        size=min(len(order),draws-s)
        for j in range(size):
            starts[s+j]=rng.integers(n)
            for t in range(sweeps):
                order[j,t]=rng.permutation(width)
                rng.random(out=uniforms[j,t])
        arrays=(train,coeff,starts[s:],order,uniforms,sample[s:])
        check(all(a.flags.c_contiguous for a in arrays) and coeff.shape==(width,Q,n) and
              coeff.dtype==np.float64 and train.max()<Q,"native buffer")
        status=kernel(n,width,*(a.ctypes.data for a in arrays),size,sweeps)
        check(status==0,("benchmark kernel",status))
    return sample,starts


def evaluate(folder,pf,j):
    raw,held=split_inputs(folder,pf,j)
    model=archive()
    kernel=library(folder)
    # The input is already filtered. Map the missing label to the archived last category.
    start=time.perf_counter()
    x=np.ascontiguousarray((raw.astype(np.int32)+20)%Q)
    coeff,steps=row_basis(x)
    middle=time.perf_counter()
    scratch,initial=integrate(kernel,x,coeff,N,model.GIBBS_SWEEPS)
    labels=(scratch+1)%Q
    stop=time.perf_counter()
    check(labels.shape==(N,raw.shape[1]) and np.isfinite(coeff).all(),pf)
    tv,sites=site_error(labels,held)
    counts=dict(within=pair_counts(labels,labels),training=pair_counts(labels,raw),
                testing=pair_counts(labels,held),tv=tv,sites=sites,deleted=int((labels==0).sum()),
                extra=0,inserted=0,starts=initial,unchanged=int((labels==raw[initial]).all(axis=1).sum()),
                maxiter=max(steps),positions=len(steps))
    return counts,dict(fit_s=middle-start,draw_s=stop-middle,total_s=stop-start)


def job(folder,pf,j):
    target=folder/"potts"/f"{pf}-{j}-potts.npz"
    if target.exists():
        return
    with threadpool_limits(limits=1):
        counts,_=evaluate(folder,pf,j)
    with target.with_suffix(".tmp").open("wb") as stream:
        np.savez_compressed(stream,**counts)
    target.with_suffix(".tmp").replace(target)


def run(folder,workers,small):
    dest=folder/"potts"
    dest.mkdir(exist_ok=True)
    manifest={path.name:digest(path) for path in [Path(__file__),SOURCE,BASE,folder/"potts_counts.dylib"]}
    key=dest/"versions.json"
    if key.exists():
        check(json.loads(key.read_text())==manifest,"use a new scratch directory for changed code")
    else:
        key.write_text(json.dumps(manifest,indent=2)+"\n")
    fits=fixed()[2]
    jobs=panel() if small else sorted(fits,key=lambda k:-int(fits[k]["width"])*int(fits[k]["n"]))
    errors=[]
    start=time.monotonic()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        todo={pool.submit(job,folder,pf,j):(pf,j) for pf,j in jobs}
        for i,task in enumerate(as_completed(todo),1):
            try:
                task.result()
            except Exception as exc:
                errors.append([*todo[task],str(exc)[:300]])
                print(errors[-1],flush=True)
            if i%50==0 or i==len(jobs):
                print(i,"folds,",len(errors),"errors,",round(time.monotonic()-start,1),"seconds",flush=True)
    (dest/"errors.json").write_text(json.dumps(errors,indent=2)+"\n")
    check(not errors,"incomplete fits")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("folder",type=Path)
    parser.add_argument("--workers",type=int,default=20)
    parser.add_argument("--panel",action="store_true")
    args=parser.parse_args()
    run(args.folder,args.workers,args.panel)

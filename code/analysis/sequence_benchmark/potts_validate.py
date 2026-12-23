"""Compare the numerical shortcut against the original objective and archived random draws."""

import contextlib
from concurrent.futures import ProcessPoolExecutor
import csv
import io
from pathlib import Path
import sys
from threadpoolctl import threadpool_limits
import numpy as np

from potts import archive, check, integrate, library, panel, REPORT, row_basis, split_inputs


def write(name,rows):
    dest=REPORT/(name+".csv")
    with dest.with_suffix(".tmp").open("w",newline="") as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    dest.with_suffix(".tmp").replace(dest)


def compare(folder,pf,x,draws,sweeps):
    m=archive()
    n,l=x.shape
    # Check fields and couplings directly in the original coordinates before testing draws.
    coeff,_=row_basis(x)
    h=coeff.sum(axis=2)
    pair=np.einsum("iak,kjb->ijab",coeff,np.eye(21)[x],optimize=True)
    pair[np.arange(l),np.arange(l)]=0
    joint=.5*(pair+pair.transpose(1,0,3,2))
    with contextlib.redirect_stdout(io.StringIO()):
        a,b=m.fit_plmdca(x,m.compute_weights(x))
        reference=m.gibbs_sample(a,b,x,n_sequences=draws,n_sweeps=sweeps)
        dense=m.gibbs_sample(h,joint,x,n_sequences=draws,n_sweeps=sweeps)
    observed,_=integrate(library(folder),x,coeff,draws,sweeps)
    row=dict(case=pf,n=n,width=l,field_max_abs=float(abs(h-a).max()),coupling_max_abs=float(abs(joint-b).max()),
             draws=draws,sweeps=sweeps,labels=draws*l,dense_mismatches=int((dense!=observed).sum()),
             archive_mismatches=int((reference!=observed).sum()))
    print(row,flush=True)
    check(not row["dense_mismatches"],pf)
    return row


def trajectory(case):
    # Independently compare one complete trajectory from each timing split.
    folder,pf,j=case
    with threadpool_limits(limits=1):
        raw,_=split_inputs(folder,pf,j)
        x=np.ascontiguousarray((raw.astype(np.int32)+20)%21)
        return compare(folder,pf,x,1,500)


def validate(folder):
    rows=[]
    for n,width in [(10,9),(21,22),(35,45)]:
        x=np.random.default_rng(n).integers(0,9,(n,width),dtype=np.int32)
        rows.append(compare(folder,"test"+str(n),x,6,4))
    for pf,j in panel():
        raw,_=split_inputs(folder,pf,j)
        x=np.ascontiguousarray((raw.astype(np.int32)+20)%21)
        rows.append(compare(folder,pf,x,3,4))
    write("validation",rows)


if __name__=="__main__":
    path=Path(sys.argv[1])
    if "--full-chain" in sys.argv:
        with ProcessPoolExecutor(max_workers=4) as pool:
            write("trajectories",list(pool.map(trajectory,[(path,pf,j) for pf,j in panel()])))
    else:
        with threadpool_limits(limits=1):
            validate(path)

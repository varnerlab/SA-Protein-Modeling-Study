"""Use the same paired estimators for Potts and audit final states against the initial rows."""

from pathlib import Path
import sys
import numpy as np

import additional_check
import additional_scores
from potts import REPORT, OUT, N, check, fixed, read, split_inputs
from potts_validate import write
from score import nearest, mean_or_na


def origins(folder):
    original={(r["pfam"],int(r["fold"]),r["method"]):r for r in read(REPORT/"fold_scores.csv")
              if r["view"]=="full"}
    cohort={r["pfam"]:r for r in read(OUT/"cohort.csv")}
    details=[]
    for (pf,j),fit in fixed()[2].items():
        raw,test=split_inputs(folder,pf,j)
        n,width=raw.shape
        held=len(test)
        c=cohort[pf]
        # Locate SA's own counts and the training index around which each chain was initialized.
        source=np.fromfile(folder/"fits"/f"{pf}-{j}.counts",dtype="<u2").reshape(-1,2)
        at=held*(held+n)
        sa_lengths=source[at:at+N*N,1].reshape(N,N).diagonal()
        sa_counts=source[at+N*N:at+N*(N+n)].reshape(n,N,2).transpose(2,1,0)
        kept=fit["kept"].split()
        anchors=np.repeat([kept.index(a) for a in fit["starts"].split()],5)
        with np.load(folder/"potts"/f"{pf}-{j}-potts.npz") as z:
            check(int(z["positions"])==width and int(z["maxiter"])<=200,(pf,j))
            for method,lengths,counts,starts in (("SA",sa_lengths,sa_counts,anchors),
                                                  ("potts",z["within"][1].diagonal(),z["training"],z["starts"])):
                check(len(starts)==N and min(starts)>=0 and max(starts)<n,(pf,j))
                eq,obs=counts
                # Equality of both lengths and the number of observed matches also enforces the same gap mask.
                exact=(eq==lengths[:,None])&(eq==np.count_nonzero(raw,axis=1))
                ids=np.divide(100.*eq,obs,out=np.full(eq.shape,np.nan),where=5*obs>=4*width)
                near=nearest(ids)
                anchor=ids[np.arange(N),starts]
                identical=int(exact[np.arange(N),starts].sum())
                check(method!="potts" or identical==int(z["unchanged"]),(pf,j,method))
                previous=original[pf,j,method]
                check(int(previous["over90"])==int((near>90).sum()),previous)
                details.append(dict(pfam=pf,panel=c["panel"],depth_band=c["depth_band"],length_band=c["length_band"],
                                    fold=j,method=method,n=n,width=width,draws=N,distinct_starts=len(set(starts)),
                                    start_valid=int(np.isfinite(anchor).sum()),start_identity=mean_or_na(anchor),
                                    start_over90=int((anchor>90).sum()),same_start=identical,
                                    training_valid=int(np.isfinite(near).sum()),training_over90=int((near>90).sum()),
                                    same_training=int(exact.any(axis=1).sum()),
                                    max_optimizer_iterations=int(z["maxiter"]) if method=="potts" else ""))
    write("origins",details)


if __name__=="__main__":
    path=Path(sys.argv[1])
    if len(sys.argv)==2:
        additional_scores.main(path,("potts",),REPORT,"potts")
        origins(path)
    else:
        additional_check.verify(path,Path(sys.argv[2]),("potts",),REPORT,"potts")

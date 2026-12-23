"""Audit source separation and independently recover identity metrics from native count records."""

from collections import defaultdict
import io
from pathlib import Path
import sys

from Bio import AlignIO
import numpy as np

from census import OUT, LETTER, families, check, read, digest
from prepare import LOCK


def integers(text):
    return [int(s)-1 for s in text.split()]


def same(x,y):
    check(np.isclose(float(x),float(y),atol=1e-9,rtol=1e-10),(x,y))


def identity(x,width):
    eligible=x[...,1] >= np.ceil(.80*width)
    return np.where(eligible,x[...,0]/np.maximum(1,x[...,1])*100.,np.nan)


def upper(x):
    i,j=np.tril_indices(len(x),-1)
    return x[i,j][np.isfinite(x[i,j])]


def maximum(x):
    return np.where(np.isfinite(x),x,-np.inf).max(axis=1)


def interpolated(x):
    ordered=np.sort(x)
    return np.interp(np.arange(1,100)*(len(x)-1)/100.,np.arange(len(x)),ordered)


def validate_source(records,meta,folder,pf,owners):
    data=np.array([list(str(s.seq).upper()) for s in records])
    encoded=np.fromfile(folder/"inputs"/(pf+".bin"),dtype=np.uint8).reshape(data.shape,order="F")
    mask=np.isin(data,list(LETTER))
    check(np.array_equal((encoded>0)&(encoded<=20),mask),pf)
    # An independent Stockholm reader confirms each column is a one-to-one relabeling.
    for col,labels,valid in zip(data.T,encoded.T,mask.T):
        mapping=dict(zip(col[valid],labels[valid]))
        check(len(mapping)==len(set(mapping.values())) and all(mapping[a]==b for a,b in zip(col[valid],labels[valid])),pf)
    folds=np.array([int(r["partition"]) for r in meta])
    gap=np.isin(data,list(".-~"))
    length=(~gap).sum(axis=1)
    for i,(record,r) in enumerate(zip(records,meta,strict=True)):
        acc=record.annotations["accession"].split(".")[0]
        check(acc==r["source"] and record.id==r["name"] and int(r["length"])==length[i],r["name"])
        for k in (acc,"".join(data[i][~gap[i]])):
            check(owners.setdefault(k,(pf,folds[i]))==(pf,folds[i]),pf)
        overlap=mask & mask[i]
        n=overlap.sum(axis=1)
        matched=(overlap & (data==data[i])).sum(axis=1)
        same_group=(n>=.8*np.maximum(length[i],length)) & (matched>=.8*n)
        check((folds[same_group]==folds[i]).all(),pf)
    return data,gap,mask,folds


def verify(folder,repeat=None):
    for file,key in LOCK.items():
        check(digest(OUT/file)==key,file)
    rows=defaultdict(list)
    for x in read(OUT/"partitions.csv"):
        rows[x["pfam"]].append(x)
    fits={(x["pfam"],int(x["fold"])):x for x in read(OUT/"fits.csv")}
    matches={(x["pfam"],int(x["fold"])):x for x in read(OUT/"matches.csv")}
    summary={(r["pfam"],r["view"],r["method"]):r for r in read(OUT/"family_scores.csv")}
    follow={(r["pfam"],r["view"]):r for r in read(OUT/"direction.csv")}
    members={r["pfam"] for r in read(OUT/"cohort.csv")}
    frame=read(OUT/"frame.csv")
    clans=[r["clan"] for r in frame if r["pfam"] in members and r["clan"]]
    past={r["clan"] for r in frame if r["status"]=="historical" and r["clan"]}
    check(len(set(clans))==len(clans) and not (set(clans)&past),"shared annotated clan")
    owners={}
    checked=0
    repeats=0
    for pf,_,text,_ in families(rows):
        records=AlignIO.read(io.StringIO(text),"stockholm")
        data,gap,standard,folds=validate_source(records,rows[pf],folder,pf,owners)
        pools=defaultdict(list)
        backwards=defaultdict(list)
        for fold in range(1,6):
            r=fits[pf,fold]
            base=Path("fits")/(pf+"-"+str(fold))
            path=folder/base.with_suffix(".counts")
            check(digest(path)==r["counts_sha256"] and digest(folder/base.with_suffix(".scores"))==r["scores_sha256"],pf)
            if repeat:
                for ext in (".fit",".scores",".counts"):
                    check(digest(folder/base.with_suffix(ext))==digest(repeat/base.with_suffix(ext)),(base,ext))
                    repeats+=1
            tr=np.flatnonzero(folds!=fold)
            te=np.flatnonzero(folds==fold)
            cols=np.flatnonzero(gap[tr].mean(axis=0)<=.5)
            train=tr[gap[tr][:,cols].mean(axis=1)<=.3]
            check(np.array_equal(train,integers(r["kept"])) and np.array_equal(cols,integers(r["columns"])),base)
            starts=integers(r["starts"])
            check(len(starts)==30 and set(starts)<=set(train) and
                  (len(train)<30 or len(set(starts))==30),base)
            check(round(max(5,2*float(r["critical"])))==int(r["temperature"]),base)
            n,h,l=len(train),len(te),len(cols)
            check([n,h,l]==[int(r[k]) for k in ("n","held","width")],base)
            with path.open("rb") as stream:
                def take(a,b):
                    return np.fromfile(stream,dtype="<u2",count=a*b*2).reshape(b,a,2).transpose(1,0,2)
                for compare in (te,train):
                    actual=take(h,len(compare))
                    joint=standard[te][:,None,cols]&standard[compare][None,:,cols]
                    eq=data[te][:,None,cols]==data[compare][None,:,cols]
                    check(np.array_equal(joint.sum(axis=2),actual[:,:,1]) and
                          np.array_equal((eq&joint).sum(axis=2),actual[:,:,0]),base)
                    if compare is te:
                        truth=upper(identity(actual,l))
                        same(len(truth),r["test_pairs"])
                a,b=[integers(matches[pf,fold][key]) for key in ("sa_rows","control_rows")]
                nearest_train=[]
                both=[]
                for method,idx in [("SA",a),("consensus_noise",b)]:
                    within=identity(take(150,150),l)
                    near=maximum(identity(take(150,n),l))
                    nearest_train.append(near)
                    by_test=identity(take(150,h),l)
                    target=maximum(by_test)
                    both.append(by_test)
                    for label,ix in (("full",np.arange(150)),("matched",idx)):
                        if label=="matched" and len(idx)<75:
                            continue
                        values=upper(within[np.ix_(ix,ix)])
                        pools[label,method].append((truth,values,target[ix],near[ix]))
                for label,ids in (("full",(range(150),range(150))),("matched",(a,b))):
                    if label=="matched" and len(a)<75:
                        continue
                    for j in range(h):
                        left_values=both[0][list(ids[0]),j]
                        right_values=both[1][list(ids[1]),j]
                        if np.isfinite(left_values).any() and np.isfinite(right_values).any():
                            backwards[label].append(np.nanmax(left_values)-np.nanmax(right_values))
                left,right=nearest_train
                check(len(a)==len(set(a))==len(b)==len(set(b))==int(matches[pf,fold]["matches"]),base)
                check(np.all(abs(left[a]-right[b])<=2+1e-10),base)
                # For sorted scalar values a two-pointer scan independently recovers maximum cardinality.
                x,y=np.sort(left[np.isfinite(left)]),np.sort(right[np.isfinite(right)])
                i=j=hits=0
                while i<len(x) and j<len(y):
                    if abs(x[i]-y[j])<=2+1e-10:
                        i+=1
                        j+=1
                        hits+=1
                    elif x[i]<y[j]:
                        i+=1
                    else:
                        j+=1
                check(hits==len(a),base)
            checked+=1
        for label,values in backwards.items():
            same(len(values),follow[pf,label]["reverse_common"])
            same(np.mean(values),follow[pf,label]["reverse_delta"])
        for (view,method),cells in pools.items():
            row=summary[pf,view,method]
            paired=[t for t in cells if len(t[0]) and len(t[1])]
            if paired:
                ref,out=[np.concatenate([t[k] for t in paired]) for k in (0,1)]
                same(abs(interpolated(ref)-interpolated(out)).mean(),row["error"])
                same(int(len(paired)>=3 and len(ref)>=10),row["eligible"])
            for k,name in ((2,"test_nn"),(3,"train_nn")):
                nearest=np.concatenate([t[k] for t in cells])
                if np.isfinite(nearest).any():
                    same(np.mean(nearest[np.isfinite(nearest)]),row[name])
    check(checked==len(fits)==675,"missing fits")
    print("Verified",checked,"train/test splits, held-out pair counts, match counts and paired endpoints.")
    if repeat:
        print(repeats,"identical fit, count and score files across two thread settings.")


if __name__=="__main__":
    verify(*map(Path,sys.argv[1:]))

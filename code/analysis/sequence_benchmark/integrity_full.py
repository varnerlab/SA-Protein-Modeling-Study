"""Cross-check only locked Pfam intervals against the separate local full-alignment archive."""

from collections import Counter, defaultdict
import csv
import gzip
from pathlib import Path
import re
import sys

from census import DATA, OUT, check, families, read
from prepare import LOCK
from census import digest

FULL=DATA/"Pfam-A.full.gz"


def blocks(keep):
    # Consume the whole gzip stream to check its trailer. Retain bodies only for selected families.
    key=b"\n//\n"
    tail=b""
    header=b""
    body=[]
    with gzip.open(FULL,"rb") as f:
        while chunk:=f.read(8<<20):
            pieces=(tail+chunk).split(key)
            tail=pieces.pop()
            for piece in pieces:
                header=(header+piece[:512])[:512]
                hit=re.search(rb"#=GF AC\s+(PF\d+\.\d+)",header)
                check(hit is not None,header[:100])
                version=hit[1].decode()
                pf=version.split(".")[0]
                if pf in keep:
                    yield pf,version,b"".join([*body,piece])
                else:
                    yield pf,version,None
                header=b""
                body=[]
            if len(tail)>515:
                complete,tail=tail[:-3],tail[-3:]
                header=(header+complete[:512])[:512]
                hit=re.search(rb"#=GF AC\s+(PF\d+)\.",header)
                check(hit is not None,header[:100])
                if hit[1].decode() in keep:
                    body.append(complete)
        check(not tail.strip() and not body and not header,"unterminated full-alignment record")


def intervals(raw,wanted=None):
    # Use the versioned source accession and original coordinates, independent of alignment column offsets.
    ac={}
    for line in raw.splitlines():
        if line.startswith(b"#=GS"):
            fields=line.split()
            if fields[2]==b"AC" and (wanted is None or fields[3] in wanted):
                ac[fields[1]]=fields[3]
        elif line and line[:1]!=b"#" and line[:2]!=b"//" and line.strip():
            name,row=line.split()
            if name not in ac:
                continue
            lo,hi=map(int,name.rsplit(b"/",1)[1].split(b"-"))
            seq=row.translate(None,b".-~").upper()
            check(len(seq)==hi-lo+1,name)
            yield name,ac[name],lo,hi,seq


def run(dest):
    check(all(digest(OUT/f)==k for f,k in LOCK.items()),"changed benchmark")
    cohort={r["pfam"]:r for r in read(OUT/"cohort.csv")}
    seed={}
    for pf,h,text,sha in families(cohort):
        check(sha==cohort[pf]["sha256"],pf)
        seed[pf]=list(intervals(text.encode("latin1")))
        check(len(seed[pf])==int(cohort[pf]["depth"]),pf)
    records=[]
    seen=set()
    totals=Counter()
    for pf,version,raw in blocks(cohort):
        check(pf not in seen,pf)
        seen.add(pf)
        if len(seen)%2000==0:
            print(len(seen),"entries read",len(records),"seed rows checked",flush=True)
        if raw is None:
            continue
        check(version==cohort[pf]["version"],pf)
        depth=int(re.search(rb"#=GF SQ\s+(\d+)",raw)[1])
        check(depth==int(cohort[pf]["full"]),pf)
        by_source=defaultdict(list)
        for _,ac,lo,hi,seq in intervals(raw,{r[1] for r in seed[pf]}):
            by_source[ac].append((lo,hi,seq))
        for i,(name,ac,lo,hi,seq) in enumerate(seed[pf],1):
            observed=set()
            conflicts=set()
            exact=False
            for a,b,x in by_source[ac]:
                exact|=(lo,hi)==(a,b)
                for k in range(max(lo,a),min(hi,b)+1):
                    observed.add(k)
                    if seq[k-lo]!=x[k-a]:
                        conflicts.add(k)
            status=("conflict" if conflicts else "same_interval" if exact else
                    "covered" if len(observed)==len(seq) else "partial" if observed else "unconfirmed")
            totals[status]+=1
            records.append(dict(pfam=pf,panel=cohort[pf]["panel"],index=i,name=name.decode(),
                                versioned_source=ac.decode(),length=len(seq),confirmed=len(observed-conflicts),
                                conflicts=len(conflicts),status=status))
    check(len(records)==7019 and {r["pfam"] for r in records}==set(cohort),len(records))
    dest.parent.mkdir(exist_ok=True,parents=True)
    with dest.with_suffix(".tmp").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(records)
    dest.with_suffix(".tmp").replace(dest)
    print(len(seen),"full families",totals)
    check(not totals["conflict"],"conflicting labels at the same accession version and coordinates")


if __name__=="__main__":
    run(Path(sys.argv[1]))

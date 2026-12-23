"""Inventory the local Pfam 36.0 seed release without running any study method."""

import csv
import gzip
import hashlib
import re
import statistics as st
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT/"reviews/sequence-benchmark"
DATA = ROOT/"code/pfam-census/data"
SOURCE = DATA/"Pfam-A.seed.gz"
SEED_HASH = "1ec6bf7787223db3cf123c0ff1ab9251d447dd5d3e983b57a233bc877a1437f0"
HISTORICAL = ROOT/"code/pfam-families/data/pfam_family_summary.csv"
LETTER = "ACDEFGHIKLMNPQRSTVWY"
MODEL = re.compile(r"(?m)^[^#\s]+_(HUMAN|MOUSE|RAT|DANRE|DROME|CAEEL|ARATH|SCHPO|YEAST)/")
OUTSIDE = re.compile(r"toxin|toxic|viru|viral|phage|retrotrans|transpos|pathogen|defen[sc]|"
                     r"venom|immun|cytokine|allerg|bacteriocin|infect|virulen|antigen|antibiotic|"
                     r"resistance|antimicrobial|effector protein|plasmid|oncogen|vaccine|apoptosis|"
                     r"hemolysin|haemolysin|interferon|parasite|capsid|bacteriophage|herpes|"
                     r"interleukin|lectin|peptidase|hormone|complement |inflamm|cytotox|"
                     r"cancer|protease|chemokine|antibody|\bT.cell\b|\bB.cell\b|\bHIV\b",re.I)


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def read(path):
    with path.open(newline="") as src:
        return list(csv.DictReader(src))


def write(name, rows):
    OUT.mkdir(parents=True, exist_ok=True)
    dest = OUT/(name+".csv")
    with dest.with_suffix(".tmp").open("w", newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    dest.with_suffix(".tmp").replace(dest)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def families(keep=None):
    check(digest(SOURCE)==SEED_HASH,"unexpected seed archive")
    with gzip.open(SOURCE,"rb") as stream:
        block=[]
        for line in stream:
            block.append(line)
            if not line.startswith(b"//"):
                continue
            raw=b"".join(block)
            block=[]
            pf=re.search(rb"(?m)^#=GF AC\s+(PF\d+)\.",raw)[1].decode()
            if keep is not None and pf not in keep:
                continue
            text=raw.decode("latin1")
            h={k:v.strip() for k,v in re.findall(r"(?m)^#=GF (ID|AC|DE|TP|SQ|CL)\s+([^\n]+)",text)}
            yield pf,h,text,hashlib.sha256(raw).hexdigest()
        check(not b"".join(block).strip(),"unfinished Stockholm file")


def parse(text):
    sources={}
    data=defaultdict(str)
    for line in text.splitlines():
        if line.startswith("#=GS"):
            fields=line.split()
            if fields[2]=="AC":
                sources[fields[1]]=fields[3].split(".")[0]
        elif line.strip() and not line.startswith(("#","//")):
            name, aligned=line.split()
            data[name]+=aligned.upper()
    return [(name,sources.get(name,""),seq) for name,seq in data.items()]


def main():
    legacy = {r["PfamID"] for r in read(HISTORICAL)}
    expected = {r["accession"]:int(r["n_seq"]) for r in read(DATA/"pfam_seed_sizes.csv")}
    full = {r["accession"]:r["n_full"] for r in read(DATA/"pfam_family_sizes.csv")}
    inventory=[]
    for pf,h,text,key in families():
        n=int(h["SQ"])
        check(expected.pop(pf)==n,pf)
        subset = "20-50" if 20<=n<=50 else "51-100" if 51<=n<=100 else ""
        label=h["ID"]+" "+h["DE"]
        reason="historical" if pf in legacy else "depth" if not subset else ""
        model=len(set(MODEL.findall(text)))
        if not reason and model<2:
            reason="fewer_than_two_model_tags"
        comments=" ".join(re.findall(r"(?m)^#=GF CC +([^\n]+)",text))
        if not reason and OUTSIDE.search(label+" "+comments):
            reason="outside_scope"
        med=width=gaps=ambiguous=sources=""
        length=""
        if not reason:
            data=parse(text)
            check(len(data)==n,pf)
            lengths=[len(re.sub(r"[.~-]","",s)) for _,_,s in data]
            med=st.median(lengths)
            width=len(data[0][2])
            gaps=1-sum(lengths)/(width*n)
            ambiguous=sum(bool(set(s)-set(LETTER+".~-")) for _,_,s in data)
            sources=len({acc for _,acc,_ in data})
            length="short" if 25<=med<=80 else "medium" if 80<med<=160 else "long" if 160<med<=350 else ""
            if not length:
                reason="length"
            elif not all(acc and len(s)==width for _,acc,s in data):
                reason="missing_source_or_width"
        inventory.append(dict(pfam=pf,version=h["AC"],name=h["ID"],description=h["DE"],kind=h["TP"],
                              clan=h.get("CL",""),depth=n,full=full.get(pf,""),depth_band=subset,model_tags=model,
                              median_length=med,length_band=length,width=width,raw_gap_fraction=gaps,
                              ambiguous_rows=ambiguous,sources=sources,duf=int(bool(re.search("DUF[0-9]|unknown function",label,re.I))),
                              membrane=int(bool(re.search("transmembrane|membrane.spanning",label,re.I))),
                              disorder=int(h["TP"]=="Disordered" or "disorder" in label.lower()),
                              status=reason or "eligible",sha256=key))
    check(not expected and len(inventory)==20795,"release coverage")
    write("frame",inventory)
    print(Counter(r["status"] for r in inventory))
    for cell in sorted({(r["depth_band"],r["length_band"]) for r in inventory if r["status"]=="eligible"}):
        rows=[r for r in inventory if r["status"]=="eligible" and (r["depth_band"],r["length_band"])==cell]
        print(cell,len(rows),[sum(r[f] for r in rows) for f in ("duf","membrane","disorder")],
              sum(r["raw_gap_fraction"]>=.3 for r in rows))


if __name__=="__main__":
    main()

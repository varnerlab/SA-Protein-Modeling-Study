"""Lock the cohort and group assignments before any method is evaluated."""

import sys
from collections import Counter
from pathlib import Path

from census import OUT, HISTORICAL, check, digest, families, parse, read, write

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"structure_audit"))
from split_audit import inputs, sha, split, ungap

STUDY = "nexus36-v1"
BANDS = ("20-50","51-100")
LENGTHS = ("short","medium","long")


def identities(data):
    return {k for _,acc,s in data for k in (acc,sha(ungap(s)))}


def select():
    frame = read(OUT/"frame.csv")
    old = {r["PfamID"] for r in read(HISTORICAL)}
    rows = {r["pfam"]:r for r in frame if r["status"]=="eligible"}
    candidates = {}
    prior = set()
    clans = {r["clan"] for r in frame if r["pfam"] in old and r["clan"]}
    for pf in old:
        prior.update(identities(inputs(pf)))
    for pf, h, text, key in families(set(rows)|old):
        data=parse(text)
        if pf in old:
            prior.update(identities(data))
        else:
            check(rows[pf]["sha256"]==key,pf)
            candidates[pf]=data
    check(set(rows)==set(candidates),"candidate inventory")
    seen=set()
    counts=Counter()
    cohort, audit, assignments = [], [], []
    # Select the balanced sample first. Only unselected annotation flags enter the supplement.
    keys=sorted(rows,key=lambda pf:sha(STUDY+"|"+pf))
    for pf in keys:
        r=rows[pf]
        cell=(r["depth_band"],r["length_band"])
        data=candidates[pf]
        kind="primary" if counts[cell]<20 else "supplement"
        identity=identities(data)
        flag=int(r["disorder"]) or int(r["membrane"])
        reason="selected"
        if kind=="supplement" and not flag:
            reason="quota_filled"
        elif r["clan"] in clans:
            reason="clan_in_use"
        elif identity & prior:
            reason="historical_overlap"
        elif identity & seen:
            reason="other_selected_overlap"
        if reason=="selected":
            # A component is indivisible. Too few components is a split failure before fitting.
            folds, components, edges=split(pf,data)
            if len(set(folds))<5:
                reason="fewer_than_five_groups"
        audit.append(dict(pfam=pf,order=len(audit)+1,draw=kind,reason=reason))
        if reason!="selected":
            continue
        if kind=="primary":
            counts[cell]+=1
        if r["clan"]:
            clans.add(r["clan"])
        seen.update(identity)
        cohort.append(dict(panel=kind,**{k:v for k,v in r.items() if k!="status"},
                           components=len(set(components)),links=len(edges)))
        for i,(name,acc,seq) in enumerate(data):
            assignments.append(dict(pfam=pf,index=i+1,source=acc,name=name,partition=folds[i]+1,
                                    component=components[i],length=len(ungap(seq)),aligned_sha256=sha(seq)))
    check(all(counts[d,l]==20 for d in BANDS for l in LENGTHS),"unfilled cell")
    write("screening",audit)
    write("cohort",cohort)
    write("partitions",assignments)
    print(Counter(x["reason"] for x in audit),len(assignments),"rows")
    for kind in ("primary","supplement"):
        chosen=[r for r in cohort if r["panel"]==kind]
        print(kind,len(chosen),[sum(int(r[k]) for r in chosen) for k in ("duf","membrane","disorder")],
              "gap≥30%",sum(float(r["raw_gap_fraction"])>=.3 for r in chosen))
        print(" ".join(r["name"] for r in chosen))
    print("panel",digest(OUT/"cohort.csv"),"partitions",digest(OUT/"partitions.csv"))


if __name__=="__main__":
    select()

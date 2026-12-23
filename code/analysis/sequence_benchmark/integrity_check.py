"""Read-only checks for drift in the benchmark and historical inputs before further analysis."""

from collections import Counter, defaultdict
import hashlib

from Bio import SeqIO

from census import ROOT, OUT, HISTORICAL, check, digest, families, parse, read
from additional import fixed

REPORT=OUT/"integrity"
OLD=OUT.parent/"evidence-audit"


def fingerprint(text):
    return hashlib.sha256(text.encode()).hexdigest()


def require_intact(record,ungapped):
    # A length check alone would miss shifted coordinates, substitutions and padding to the original width.
    check(len(ungapped)==int(record["raw"]) and fingerprint(ungapped)==record["raw_ungapped_sha256"],
          ("not the recorded intact seed interval",record["pfam"],record["name"]))


def verify_source():
    _,_,fits=fixed()
    held={(r["pfam"],r["index"]):r for r in read(REPORT/"held.csv")}
    full={(r["pfam"],r["index"]):r for r in read(REPORT/"full.csv")}
    check(held.keys()==full.keys() and len(held)==7019,"interval count")
    cohort={r["pfam"]:r for r in read(OUT/"cohort.csv")}
    training=defaultdict(dict)
    for row in read(REPORT/"training_rows.csv"):
        key=(row["pfam"],row["index"])
        fold=int(row["fold"])
        check(fold not in training[key],"repeated training assignment")
        training[key][fold]=row
    check(training.keys()==held.keys(),"missing training history")
    count=removed=0
    for pf,header,text,key in families(cohort):
        check(key==cohort[pf]["sha256"] and header["AC"]==cohort[pf]["version"],pf)
        for i,(name,ac,seq) in enumerate(parse(text),1):
            a,b=held[pf,str(i)],full[pf,str(i)]
            check(a["name"]==b["name"]==name and b["versioned_source"].split(".")[0]==ac,name)
            check(a["raw"]==b["length"] and int(b["conflicts"])==0 and
                  0<=int(b["confirmed"])<=int(a["raw"]),name)
            raw=seq.translate(str.maketrans("","",".-~"))
            require_intact(a,raw)
            assigned=training[pf,str(i)]
            check(set(assigned)==set(range(1,6))-{int(a["fold"])},name)
            for j,r in assigned.items():
                check((str(i) in fits[pf,j]["kept"].split())==bool(int(r["kept"])),name)
                check(int(r["raw"])==len(raw)==sum(int(r[k]) for k in
                      ("removed_by_columns","retained_ambiguous","observed_after_mask")),name)
            cols=fits[pf,int(a["fold"])]["columns"].split()
            retained="".join(seq[int(j)-1] for j in cols if seq[int(j)-1] not in ".-~")
            check(len(raw)-len(retained)==int(a["removed"]),name)
            check(len(retained)==int(a["scored"])+int(a["retained_ambiguous"]),name)
            if retained!=raw:
                # Demonstrate that a filtered copy would be rejected if passed as the natural interval.
                try:
                    require_intact(a,retained)
                except ValueError:
                    removed+=1
                else:
                    raise ValueError(("accepted a shortened sequence",name))
            count+=1
    check(count==7019 and removed==4141,"unexpected interval accounting")
    print(count,"seed intervals verified.",removed,"shortened views rejected as intact inputs.")


def archive():
    files={}
    for name in ("data/evidence_inputs","data/structure_inputs","data/sequence_inputs",
                 "structure/scoring_inputs","structure/confidence_inputs","consensus/inputs","controls/control_inputs"):
        for row in read(OLD/(name+".csv")):
            check(files.setdefault(row["file"],row["sha256"])==row["sha256"],row["file"])
    for path,key in files.items():
        check(digest(ROOT/path)==key,path)
    print(len(files),"unique historical input files agree with the audit manifests.")
    archive_rows={(r["family"],int(r["index"])):r for r in read(OLD/"controls/seeds.csv")}
    counts=Counter()
    for c in read(HISTORICAL):
        pf,group=c["PfamID"],c["Family"]
        for kind in ("stored","sa_generation","sa_retrieval","potts","hmm","evodiff","msat"):
            base="pfam-families" if kind in ("stored","sa_generation","sa_retrieval") else "baselines"
            path=ROOT/"code"/base/"data"/pf/(kind+"_sequences.fasta")
            check(str(path.relative_to(ROOT)) in files,path)
            ids=defaultdict(list)
            records=list(SeqIO.parse(path,"fasta"))
            check(len(records)==(int(c["K"]) if kind=="stored" else 150),path)
            for i,rec in enumerate(records,1):
                seq=str(rec.seq).upper()
                clean=seq.translate(str.maketrans("","",".-~"))
                check(clean and set(clean)<=set("ACDEFGHIKLMNPQRSTVWYB"),(path,i))
                ids[rec.description].append(fingerprint(seq))
                if kind in ("stored","sa_generation","sa_retrieval"):
                    check(len(seq)==int(c["L"]),(path,i))
                if kind=="stored":
                    r=archive_rows[group,i]
                    check(r["name"]==rec.id and r["filtered_sha256"]==fingerprint(clean),rec.id)
                    changed=int(r["removed"])>0
                    check(changed==(r["seed_sha256"]!=r["filtered_sha256"]),rec.id)
                    counts["shortened"]+=changed
                    counts["shortened_in_structures"]+=changed*int(r["stored_comparison"])
                counts["records"]+=1
            if len(ids)<len(records):
                check(kind=="msat" and all(len(set(v))==len(v) for v in ids.values()),path)
                counts["repeated_header_files"]+=1
            counts["files"]+=1
    print(dict(counts))
    check(counts==Counter(files=56,records=8119,shortened=242,shortened_in_structures=162,
                          repeated_header_files=6),"historical inventory changed")


def main():
    for row in read(REPORT/"checksums.csv"):
        check(digest(ROOT/row["file"])==row["sha256"],row["file"])
    verify_source()
    archive()
    print("Local integrity checks passed. Scope and exclusions are in reviews/sequence-benchmark/integrity/README.md.")


if __name__=="__main__":
    main()

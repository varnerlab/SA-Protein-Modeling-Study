"""Cross-check the archive audit and replay local score calculations without loading ESMFold."""

import argparse
import io
import json
import re
import statistics as st
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

import numpy as np
from Bio import AlignIO, SeqIO
from Bio.SeqUtils import seq1

from backend_check import OUT, WEIGHTS, failures, panel, write
from control_pilot import select
from controls import SEEDS, STANDARD, sha
from references import ROOT, OUT as STRUCT, DOM, TM, check, digest, read

BUNDLE = OUT/"local_predictions.zip"


def close(x, y):
    check(np.isclose(float(x), float(y), atol=1e-10, rtol=1e-10), (x,y))


def independent():
    for r in read(OUT/"control_inputs.csv"):
        check(digest(ROOT/r["file"]) == r["sha256"], r["file"])
    audit = read(OUT/"seeds.csv")
    splits = read(OUT/"split_dry_run.csv")
    sets = read(OUT/"split_checks.csv")
    raw = read(STRUCT/"observations.csv")
    for family in read(SEEDS/"pfam_family_summary.csv"):
        f, pf = family["Family"], family["PfamID"]
        seed = AlignIO.read(SEEDS/pf/(pf+"_seed.sto"), "stockholm")
        stored = list(SeqIO.parse(SEEDS/pf/"stored_sequences.fasta", "fasta"))
        records = [r for r in audit if r["family"] == f]
        groups = [r for r in splits if r["family"] == f]
        keys = defaultdict(set)
        lengths = {}
        for i, (s, t, r, group) in enumerate(zip(seed, stored, records, groups, strict=True), 1):
            check(s.id == t.id == r["name"] == group["name"], s.id)
            strings = [re.sub("[.~-]","",str(rec.seq).upper()) for rec in (s,t)]
            check(list(map(sha,strings)) == [r["seed_sha256"],r["filtered_sha256"]], r)
            check(len(strings[0])-len(strings[1]) == int(r["removed"]), r)
            check(group["uniprot"] == s.annotations["accession"].split(".")[0],r)
            for field in ("uniprot","component"):
                keys[group[field]].add(group["partition"])
            lengths[i] = tuple(map(len,strings))
        check(all(len(p) == 1 for p in keys.values()), f)
        # Use a matrix of valid positions to verify no cross-partition near matches.
        matrix = np.array([list(str(s.seq).upper()) for s in seed])
        valid = np.isin(matrix, list(STANDARD))
        for i, a in enumerate(groups):
            overlap = valid & valid[i]
            counts = overlap.sum(axis=1)
            compared = np.maximum([l[0] for l in lengths.values()], lengths[i+1][0])
            matches = (overlap & (matrix == matrix[i])).sum(axis=1)
            for j in np.flatnonzero((counts >= .8*compared) & (matches >= .8*counts)):
                check(a["partition"] == groups[j]["partition"], (f,i,j))
        for split in [s for s in sets if s["family"] == f]:
            train = matrix[[r["partition"] != split["partition"] for r in groups]]
            gaps = np.isin(train,["-","~","."])
            filtered = gaps[:,gaps.mean(axis=0) <= .5]
            close(filtered.shape[1], split["train_columns"])
            close((filtered.mean(axis=1) <= .3).sum(), split["train_retained"])
        for p in ("ESMFold", "AF2"):
            rows = [r for r in raw if r["family"] == f and r["predictor"] == p]
            ctrl = [r for r in rows if r["method"] == "Stored"]
            gen = [r for r in rows if r["method"] == "SA generation"]
            same = np.array([a==b for a,b in (lengths[int(r["index"])] for r in ctrl)])
            size = np.array([int(r["query_length"]) == int(family["L"]) for r in ctrl])
            filters = dict(all=np.ones(len(ctrl),bool), intact=same, shortened=~same, intact_equal_length=same & size)
            for row in [r for r in read(OUT/"subgroups.csv") if r["family"]==f and r["predictor"]==p]:
                use = filters[row["subset"]]
                close(use.sum(),row["n"])
                for k in ("tm_ref","tm_query","plddt_ca","ref_coverage","query_coverage"):
                    delta = row["delta_"+k]
                    if use.any():
                        close(delta,np.mean([float(a[k]) for a in gen])-np.mean(np.array([float(a[k]) for a in ctrl])[use]))
                    else:
                        check(delta == "",row)
            for b in [r for r in read(OUT/"replacement_bounds.csv") if r["family"]==f and r["predictor"]==p]:
                k = b["metric"]
                d = [int(r["observed"]) for r in read(STRUCT/"manifest_v1.csv")
                     if r["family"] == f and r["analysis"] == "primary"]
                caps = []
                for i, r in enumerate(ctrl):
                    length = lengths[int(r["index"])][0]
                    top = [min(1, .000005+(x/length if k=="tm_query" else length/x)) for x in d]
                    caps.append(float(r[k]) if same[i] else np.mean(top))
                sa = np.mean([float(r[k]) for r in gen])
                close(sa-np.mean(caps), b["min_delta"])
                close(np.mean(np.where(same, caps, float(b["mean_to_tie"]))),sa)
    print("Biopython seed, split, subgroup and bound checks passed.")


def freeze(path):
    # Include all completed paired jobs, including any prefetched cases past the stopping index.
    check(not BUNDLE.exists(), "Use a new version for a new run")
    with ZipFile(BUNDLE.with_suffix(".tmp"),"w",compression=ZIP_DEFLATED) as z:
        for directory in ("paired", "pilot"):
            for item in sorted((path/directory).iterdir()):
                if item.suffix in (".json",".npz",".pdb"):
                    z.write(item, item.relative_to(path))
    BUNDLE.with_suffix(".tmp").replace(BUNDLE)


def fit(path, target):
    # Read printed scores in output order as an independent check of normalization.
    txt = subprocess.check_output([TM,path,target], text=True, cwd=ROOT)
    fields = [line for line in txt.splitlines() if line.startswith("TM-score=")]
    query, ref = [float(line.split()[1]) for line in fields]
    a, b = re.search(r"Aligned length=\s*(\d+), RMSD=\s*([\d.]+)", txt).groups()
    nq, nr = map(int,re.findall(r"Length of Chain_[12]:\s*(\d+)",txt))
    return dict(tm_ref=ref, tm_query=query, rmsd=float(b), aligned=int(a),
                query_coverage=int(a)/nq, ref_coverage=int(a)/nr)


def verify_prediction(archive, name, r, key, dest, old=None):
    pdb = archive.read(name+".pdb")
    dest.write_bytes(pdb)
    check(digest(dest) == r["pdb_sha256"], name)
    ca = [line for line in pdb.decode().splitlines() if line.startswith("ATOM") and line[12:16].strip()=="CA"]
    check(sha(seq1("".join(line[17:20] for line in ca))) == key and len(ca) == int(r["length"]),name)
    with np.load(io.BytesIO(archive.read(name+".npz")),allow_pickle=False) as arrays:
        check(np.all(arrays["atom_mask"][:,1] == 1),name)
        check(np.allclose(arrays["xyz"][:,1], [list(map(float,line[30:54].split())) for line in ca],
                          atol=.00051,rtol=0),name)
        close(r["new_ca_raw"],100*np.mean(arrays["plddt"][:,1],dtype=float))
        close(r["new_ca"],100*np.mean([float(line[60:66]) for line in ca]))
    scores = [fit(dest,(DOM/d["domain"]).relative_to(ROOT)) for d in read(STRUCT/"manifest_v1.csv")
              if d["family"]==r["family"] and d["analysis"]=="primary"]
    if old is None:
        for k in scores[0]:
            close(r[k],st.mean(s[k] for s in scores))
    else:
        close(r["direct"],fit(dest,old["file"])["tm_ref"])
        for k in ("ref","query"):
            close(r["new_"+k],st.mean(s["tm_"+k] for s in scores))
        for k, source, threshold in (("ca","plddt_ca",70),("ref","tm_ref",.5)):
            close(r["old_"+k],old[source])
            close(r["delta_"+k],float(r["new_"+k])-float(old[source]))
            close(r["flip_"+k],int((float(r["new_"+k])>threshold) != (float(old[source])>threshold)))


def local():
    plan = panel()
    check(plan == read(OUT/"backend_panel.csv"), "panel")
    expected = [r["sequence_sha256"] for r, _ in select()]
    pilot = read(OUT/"pilot_scores.csv")
    check([r["sequence_sha256"] for r in pilot] == expected, "pilot incomplete")
    pairs = read(OUT/"backend_pairs.csv")
    check([r["observation"] for r in pairs] == [r["observation"] for r in plan[:len(pairs)]], "order")
    check(len(pairs) == len(plan) or failures(pairs,len(plan)), "pending")
    check(not failures(pairs[:-1],len(plan)), "late stop")
    repeat, = read(OUT/"backend_repeat.csv")
    check(repeat["pdb_sha256"] == pairs[0]["pdb_sha256"], "repeat")
    completed = {r["observation"] for r in pairs}
    extra = []
    with ZipFile(BUNDLE) as archive, tempfile.TemporaryDirectory() as tmp:
        check(json.loads(archive.read("paired/settings.json"))["weights"] == WEIGHTS, "weights")
        dest = Path(tmp)/"check.pdb"
        for r, old in zip(pairs,plan):
            verify_prediction(archive,"paired/obs"+r["observation"],r,old["sequence_sha256"],dest,old)
        verify_prediction(archive,"paired/repeat",repeat,plan[0]["sequence_sha256"],dest,plan[0])
        for old in plan:
            name = "paired/obs"+old["observation"]
            if old["observation"] not in completed and name+".json" in archive.namelist():
                result=json.loads(archive.read(name+".json"))
                verify_prediction(archive,name,result,old["sequence_sha256"],dest,old)
                extra.append(result)
        for r in pilot:
            key=r["sequence_sha256"]
            verify_prediction(archive,"pilot/"+key,r,key,dest)
    if extra:
        write("backend_prefetch",extra)
    print("Verified",len(pairs),"planned pairs,",len(extra),"additional completed cases, repeat and 32 pilot results.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--capture", type=Path)
    args = parser.parse_args()
    independent()
    if args.capture:
        freeze(args.capture)
    if not args.archive_only:
        local()

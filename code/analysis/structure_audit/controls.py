"""Reconcile the natural controls with the original seed alignments and both archived predictors."""

import hashlib
import math
import re
import statistics as st
from collections import defaultdict

from backend_check import OUT, write
from references import ROOT, OUT as STRUCT, check, digest, read

SEEDS = ROOT/"code/pfam-families/data"
REPLAY = OUT.parent/"consensus"
GAPS = ".-~"
STANDARD = set("ACDEFGHIKLMNPQRSTVWY")
PREDICTORS = ("ESMFold", "AF2")


def sha(seq):
    return hashlib.sha256(seq.encode()).hexdigest()


def ungap(seq):
    return "".join(c for c in seq if c not in GAPS)


def seed_records(family):
    pf = family["PfamID"]
    seed = SEEDS/pf/(pf+"_seed.sto")
    stored = SEEDS/pf/"stored_sequences.fasta"
    raw = defaultdict(str)
    text = seed.read_text()
    accession = re.search(r"^#=GF AC\s+(\S+)", text, re.M)[1]
    for line in text.splitlines():
        if line.strip() and not line.startswith(("#", "//")):
            name, seq = line.split()
            raw[name] += seq.upper()
    check(accession.split(".")[0] == pf and len(raw) == int(re.search(r"^#=GF SQ\s+(\d+)", text, re.M)[1]), seed)
    columns = list(zip(*raw.values(), strict=True))
    keep = [i for i, col in enumerate(columns) if 2*sum(c in GAPS for c in col) <= len(raw)]
    check(len(keep) == int(family["L"]), pf)
    archived = [(lines[0], "".join(lines[1:]).upper()) for lines in
                (record.splitlines() for record in stored.read_text().split(">")[1:])]
    records = []
    for name, aligned in raw.items():
        natural = ungap(aligned)
        source, interval = name.rsplit("/", 1)
        first, last = map(int, interval.split("-"))
        check(last-first+1 == len(natural), name)
        filtered = "".join(aligned[j] for j in keep)
        # In these eight seeds every row passes the second filter.
        check(10*sum(c in GAPS for c in filtered) <= 3*len(filtered), name)
        check(archived[len(records)] == (name, filtered), name)
        records.append((name, source, natural, ungap(filtered)))
    check(len(records) == len(archived) == int(family["K"]), pf)
    return accession, records, [seed, stored]


def summarize(f, predictor, generated, controls, lengths, groups):
    metrics = ["query_length", "tm_ref", "tm_query", "ref_coverage", "query_coverage", "plddt_ca"]
    means = {k: st.mean(float(r[k]) for r in generated) for k in metrics}
    check(len(generated) == 50 and all(int(r["query_length"]) == means["query_length"] for r in generated), f)
    n = int(means["query_length"])
    result = []
    for condition, indices in groups.items():
        subset = [controls[i] for i in indices]
        row = dict(family=f, predictor=predictor, subset=condition, n=len(subset), sa_n=len(generated),
                   sa_length=n, equal_length=sum(int(r["query_length"]) == n for r in subset),
                   natural_length=st.mean(lengths[i] for i in indices) if indices else "")
        for k in metrics:
            if k != "query_length":
                row["sa_"+k] = means[k]
            row["control_"+k] = st.mean(float(r[k]) for r in subset) if subset else ""
            row["delta_"+k] = means[k]-row["control_"+k] if subset else ""
        result.append(row)
    return result


def main():
    files = [SEEDS/"pfam_family_summary.csv", STRUCT/"observations.csv", ROOT/"code/src/Protein.jl",
             ROOT/"code/pfam-families/run_pfam_families.jl", REPLAY/"inputs.csv", REPLAY/"pairs.csv",
             STRUCT/"manifest_v1.csv", ROOT/"code/structure-validation/bin/TMalign"]
    rows = read(files[1])
    replay_hash = {r["file"]: r["sha256"] for r in read(REPLAY/"inputs.csv")}
    folded = defaultdict(set)
    for r in rows:
        folded[r["family"], r["predictor"]].add(r["sequence_sha256"])
    inventory, history, estimates, budgets = [], [], [], []
    for family in read(files[0]):
        f, pf = family["Family"], family["PfamID"]
        accession, records, sources = seed_records(family)
        files.extend(sources)
        count = min(len(records), 50)
        by_model = {p: [r for r in rows if r["family"] == f and r["predictor"] == p] for p in PREDICTORS}
        controls = {p: {int(r["index"]): r for r in obs if r["method"] == "Stored"}
                    for p, obs in by_model.items()}
        check(all(set(c) == set(range(1, count+1)) for c in controls.values()), f)
        groups = {"all": [], "intact": [], "shortened": [], "intact_equal_length": []}
        lengths, lost, originals = {}, [], set()
        for i, (name, source, natural, filtered) in enumerate(records, 1):
            removed = len(natural)-len(filtered)
            ambiguous = "".join(sorted(set(natural)-STANDARD))
            condition = "shortened" if removed else "intact"
            check(removed >= 0 and (removed or natural == filtered), name)
            key = sha(natural)
            inventory.append(dict(family=f, accession=accession, index=i, name=name, source=source,
                                  seed_length=len(natural), filtered_length=len(filtered), removed=removed,
                                  ambiguity=ambiguous, seed_sha256=key, filtered_sha256=sha(filtered),
                                  stored_comparison=int(i<=count), status=condition,
                                  **{"seed_match_"+p: int(key in folded[f,p]) for p in PREDICTORS}))
            if i > count:
                continue
            check(not ambiguous, name)
            for p in PREDICTORS:
                row = controls[p][i]
                check(sha(filtered) == row["sequence_sha256"] and len(filtered) == int(row["query_length"]), name)
            groups["all"].append(i)
            groups[condition].append(i)
            if not removed and len(natural) == int(family["L"]):
                groups["intact_equal_length"].append(i)
            lengths[i] = len(natural)
            originals.add(key)
            lost.append(removed)
        b = max(2*float(family["β_star"]), 5)
        check(round(b) == int(family["β_generation"]), f)
        history.append(dict(family=f, training=len(records), source_names=len({r[1] for r in records}),
                            stored=count, intact=len(groups["intact"]), shortened=len(groups["shortened"]),
                            intact_equal_length=len(groups["intact_equal_length"]), max_removed=max(lost),
                            total_removed=sum(lost), beta_generation=round(b), ceiling=math.ceil(b)))
        replay = REPLAY/"replay"/(pf+".csv")
        check(digest(replay) == replay_hash[str(replay.relative_to(ROOT))], replay)
        files.extend([replay,SEEDS/pf/"sa_generation_sequences.fasta"])
        noise = [sha(r["sequence"]) for r in read(replay)]
        check(len(noise) == 150, f)
        for p, obs in by_model.items():
            generated = [r for r in obs if r["method"] == "SA generation"]
            estimates.extend(summarize(f, p, generated, controls[p], lengths, groups))
            generated_keys = {r["sequence_sha256"] for r in generated}
            filtered_keys = {r["sequence_sha256"] for r in controls[p].values()}
            noise_keys = set(noise[:50])
            full = generated_keys | filtered_keys | originals | noise_keys
            budgets.append(dict(family=f, predictor=p, stored_rows=count, intact_distinct=len(originals),
                                intact_missing=len(originals-folded[f,p]), noise_distinct=len(noise_keys),
                                noise_missing=len(noise_keys-folded[f,p]), missing=len(full-folded[f,p]),
                                same_backend_distinct=len(full), same_backend_rows=100+2*count))
    check(len(inventory) == 919 and sum(r["stored_comparison"] for r in inventory) == 376, "seed inventory")
    for name, records in (("seeds",inventory), ("filtering",history), ("subgroups",estimates), ("workload",budgets)):
        write(name, records)
    write("control_inputs", [dict(file=str(path.relative_to(ROOT)), sha256=digest(path)) for path in files])
    print("Reconciled", len(inventory), "seed intervals and", 2*sum(r["stored"] for r in history), "predictions.")


if __name__ == "__main__":
    main()

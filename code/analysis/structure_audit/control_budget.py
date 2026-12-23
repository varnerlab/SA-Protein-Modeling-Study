"""Count only existing archive inputs and estimate serial inference time from measured CPU runs."""

from collections import defaultdict

import numpy as np
from Bio import SeqIO

from backend_check import OUT, write
from controls import SEEDS, REPLAY, STANDARD, seed_records, sha
from references import ROOT, check, digest, read


def main():
    times = defaultdict(list)
    jobs = []
    for src in ["backend_pairs","pilot_scores"]:
        for r in read(OUT/(src+".csv")):
            times[r["family"]].append(float(r["seconds"]))
    checksums = {r["file"]:r["sha256"] for r in read(REPLAY/"inputs.csv")}
    pairs = read(REPLAY/"pairs.csv")
    for family in read(SEEDS/"pfam_family_summary.csv"):
        f, pf = family["Family"], family["PfamID"]
        _, inputs, _ = seed_records(family)
        stored = [r[3] for r in inputs[:50]]
        original = [r[2] for r in inputs[:50]]
        gen, cn = SEEDS/pf/"sa_generation_sequences.fasta", REPLAY/"replay"/(pf+".csv")
        for path in (gen, cn):
            check(digest(path)==checksums[str(path.relative_to(ROOT))],path)
        sa = [str(r.seq) for r in SeqIO.parse(gen,"fasta")]
        baseline = [r["sequence"] for r in read(cn)]
        check(len(sa) == len(baseline) == 150, f)
        matches = [(int(r["sa_row"])-1,int(r["control_row"])-1) for r in pairs
                   if r["family"]==f and r["view"]=="within_2pp"]
        # The first and fourth output of each historical chain spread the sample across all 30 starts.
        balanced = [i for i in range(150) if i%5 in (0,3)]
        scenarios = [
            ("archive_50", sa[:50], baseline[:50], stored+original),
            ("all_chains_60", [sa[i] for i in balanced], baseline[:60], stored+original),
            ("matched_only", [sa[i] for i,_ in matches], [baseline[j] for _,j in matches], []),
            ("restore_only", [], [], [s for s,t in zip(stored,original) if s!=t] +
             [t for s,t in zip(stored,original) if s!=t])]
        for name,a,b,c in scenarios:
            check(len(a) == len(b) and all(set(s)<=STANDARD for s in a+b+c),f)
            unique = {sha(s):len(s) for s in a+b+c}
            n = len(unique)
            q1, med, q3 = np.quantile(times[f],[.25,.5,.75])
            jobs.append(dict(scenario=name,family=f,sa_rows=len(a),noise_rows=len(b),natural_rows=len(c),
                             distinct=n, min_length=min(unique.values()),max_length=max(unique.values()),
                             timing_n=len(times[f]),median_seconds=med,
                             q1_hours=n*q1/3600,median_hours=n*med/3600,q3_hours=n*q3/3600))
    write("budget",jobs)
    for name in dict.fromkeys(r["scenario"] for r in jobs):
        selected = [r for r in jobs if r["scenario"]==name]
        print(name, sum(r["distinct"] for r in selected),
              [round(sum(r[k] for r in selected),2) for k in ("q1_hours","median_hours","q3_hours")])


if __name__ == "__main__":
    main()

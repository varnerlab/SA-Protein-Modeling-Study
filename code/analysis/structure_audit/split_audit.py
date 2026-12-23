"""Dry run a grouped split of raw Pfam rows. No models are fitted and no scores are used."""

from collections import defaultdict
from itertools import combinations

from backend_check import write
from controls import GAPS, SEEDS, STANDARD, sha, ungap
from references import check, read

FOLDS = 5


def inputs(pf):
    aligned, accessions = defaultdict(str), {}
    for line in (SEEDS/pf/(pf+"_seed.sto")).read_text().splitlines():
        fields = line.split()
        if line.startswith("#=GS") and fields[2] == "AC":
            accessions[fields[1]] = fields[3].split(".")[0]
        elif fields and not line.startswith(("#", "//")):
            name, seq = fields
            aligned[name] += seq.upper()
    check(set(aligned) == set(accessions), pf)
    return [(name, accessions[name], seq) for name, seq in aligned.items()]


def linked(a, b):
    # Require paired standard letters over at least 80% of each intact interval.
    x, y = a[2], b[2]
    if a[1] == b[1] or ungap(x) == ungap(y):
        return True
    pairs = [(p, q) for p, q in zip(x,y,strict=True) if p in STANDARD and q in STANDARD]
    return (5*len(pairs) >= 4*max(len(ungap(x)), len(ungap(y))) and
            5*sum(p == q for p, q in pairs) >= 4*len(pairs))


def split(pf, records):
    # Connected components keep all intervals from a protein in the same partition.
    n = len(records)
    group = list(range(n))
    edges = []
    for i, j in combinations(range(n), 2):
        if linked(records[i], records[j]):
            edges.append((i,j))
            old, new = group[j], group[i]
            if old != new:
                group = [new if k == old else k for k in group]
    blocks = defaultdict(list)
    for i, k in enumerate(group):
        blocks[k].append(i)
    sizes = [0]*FOLDS
    block_counts = [0]*FOLDS
    assignment, ids = {}, {}
    for members in blocks.values():
        name = "|".join(sorted(records[i][0] for i in members))
        ids[group[members[0]]] = sha(pf+"|"+name)
    for k in sorted(blocks, key=lambda k: (-len(blocks[k]), ids[k])):
        fold = min(range(FOLDS), key=lambda f: (sizes[f],block_counts[f],f))
        sizes[fold] += len(blocks[k])
        block_counts[fold] += 1
        for i in blocks[k]:
            assignment[i] = fold
    check(all(assignment[i] == assignment[j] for i, j in edges), pf)
    return [assignment[i] for i in range(n)], [ids[k] for k in group], edges


def main():
    manifest, diagnostics, owners = [], [], {}
    for family in read(SEEDS/"pfam_family_summary.csv"):
        f, pf = family["Family"], family["PfamID"]
        data = inputs(pf)
        # This dry run handles independent families. Require a joint split if sources overlap.
        for name, acc, seq in data:
            for key in (acc, sha(ungap(seq))):
                check(owners.setdefault(key, pf) == pf, "Cross-family link, assign jointly")
        folds, groups, edges = split(pf, data)
        for i, (name, acc, seq) in enumerate(data):
            manifest.append(dict(family=f, pfam=pf, index=i+1, name=name, uniprot=acc, component=groups[i],
                                 partition=folds[i]+1, ambiguous=int(bool(set(ungap(seq))-STANDARD))))
        for test in range(FOLDS):
            # Compute gaps only on training rows after assigning the test partition.
            train = [r[2] for i,r in enumerate(data) if folds[i] != test]
            held = [r for i,r in enumerate(data) if folds[i] == test]
            columns = [j for j,col in enumerate(zip(*train,strict=True)) if 2*sum(c in GAPS for c in col) <= len(train)]
            check(columns and held, pf)
            retained = sum(10*sum(seq[j] in GAPS for j in columns) <= 3*len(columns) for seq in train)
            diagnostics.append(dict(family=f, partition=test+1, raw=len(data), sources=len({r[1] for r in data}),
                                    groups=len(set(groups)), held_rows=len(held),
                                    held_groups=len({k for i,k in enumerate(groups) if folds[i]==test}),
                                    held_ambiguous=sum(bool(set(ungap(r[2]))-STANDARD) for r in held),
                                    train_raw=len(train), train_retained=retained, train_columns=len(columns),
                                    repeated_starts_required=int(retained < 30), links=len(edges),
                                    links_crossing=sum(folds[i]!=folds[j] for i,j in edges)))
    check(len(manifest) == 919 and len(diagnostics) == 40, "split coverage")
    write("split_dry_run", manifest)
    write("split_checks", diagnostics)
    print(len(diagnostics), "partition checks,", len({r["component"] for r in manifest}), "groups")


if __name__ == "__main__":
    main()

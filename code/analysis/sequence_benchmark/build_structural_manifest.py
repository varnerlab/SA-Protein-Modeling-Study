"""Assemble the folding manifest for the structural comparison.

Three arms enter one manifest. Stochastic attention and consensus with noise come from the
recovered benchmark draws, allocated by chain. The natural arm comes from the intact domain
release, not from the benchmark.

That last point is the one worth stating plainly. The benchmark's test rows are alignment
rows, already cut down to the columns a fold retained, so projecting them would hand the
predictor a shortened domain. Across the four pilot families it would drop 519 residues from
26 of the 52 controls, and PF07814 row 32 would fall from 507 residues to 316. The intact
release stores each domain whole with its own SHA-256, and this module checks every sequence
against that digest, so a truncated control cannot reach the predictor unnoticed.

The allocation follows the analysis plan: observation one from each of the 30 chains for the
reduced allocation, observations one and four for the full one, the matching count of
consensus draws, and every eligible held-out domain.
"""

import argparse
import collections
import csv
import hashlib
import os

from census import LETTER, OUT, check, read

SAMPLES_PER_CHAIN = 5
CHAINS = 30

# Observation indices within a chain, zero-based, as reference_budget.py defines them -
ALLOCATIONS = {"reduced": (0,), "full": (0, 3)}
LEDGER = OUT / "intact/data/ledger.csv"
FASTA = OUT / "intact/data/primary.fasta"
DECISIONS = OUT / "structure-inventory/review/decisions.csv"


def read_fasta(path):
    """Read the intact release, which stores one whole domain per record."""
    records, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
            records[name] = []
        elif name:
            records[name].append(line)
    return {k: "".join(v) for k, v in records.items()}


def sa_draws(allocation):
    """Draw indices for the stochastic attention arm, one or two from each chain."""
    offsets = ALLOCATIONS[allocation]
    return sorted(c * SAMPLES_PER_CHAIN + o + 1 for c in range(CHAINS) for o in offsets)


def roster(panels, only):
    """Families to fold, taken from the reference decisions rather than chosen here."""
    rows = list(csv.DictReader(open(DECISIONS)))
    chosen = [r for r in rows if r["group"] in panels]
    if only:
        wanted = set(only)
        missing = wanted - {r["pfam"] for r in chosen}
        check(not missing, f"not in the {'/'.join(sorted(panels))} panel: {sorted(missing)}")
        chosen = [r for r in chosen if r["pfam"] in wanted]
    check(chosen, "the roster is empty")
    return {r["pfam"]: r for r in chosen}


def natural_arm(families, splits, writer, counts):
    """Emit every eligible held-out domain, whole, checked against its recorded digest.

    A domain that comes from the same accession as its family's reference is left out. The
    analysis plan asks for that, and reference_budget.py applies the same rule, because
    scoring a control against a structure solved from its own source compares a sequence with
    itself rather than with an independent domain. Three such controls exist, all in the
    sensitivity panel.
    """
    sequences = read_fasta(FASTA)
    by_id = {}
    for row in csv.DictReader(open(LEDGER)):
        by_id[row["id"]] = row
    for identifier, sequence in sorted(sequences.items()):
        row = by_id.get(identifier)
        check(row is not None, f"{identifier} is in the FASTA but not the ledger")
        if row["pfam"] not in families or row["eligible"] != "1":
            continue
        if int(row["fold"]) not in splits:
            continue
        reference = families[row["pfam"]]["accession"]
        if reference and row["source"] == reference:
            counts["natural_same_accession"] += 1
            continue

        # The ledger's digest is what makes a shortened control detectable -
        digest = hashlib.sha256(sequence.encode()).hexdigest()
        check(digest == row["sha256"],
              f"{identifier}: sequence does not match its recorded digest, so the intact "
              "release and this manifest disagree about the domain")
        check(len(sequence) == int(row["length"]),
              f"{identifier}: {len(sequence)} residues against {row['length']} recorded")
        check(all(c in LETTER for c in sequence),
              f"{identifier}: a residue outside the 20 standard letters")
        writer.writerow({"record_id": f"{row['pfam']}|{row['fold']}|natural|{row['index']}",
                         "sequence": sequence,
                         "pfam": row["pfam"], "split": row["fold"], "arm": "natural",
                         "draw": "", "sa_chain": "", "chain_observation": "",
                         "seed_row": row["index"],
                         # fold.py writes its own "source" column, so the accession cannot
                         # travel under that name.
                         "seed_accession": row["source"],
                         "ledger_id": identifier, "length": len(sequence)})
        counts["natural"] += 1


def generated_arms(derived, families, splits, allocation, writer, counts):
    """Emit the stochastic attention and consensus draws the allocation selects."""
    keep_sa = set(sa_draws(allocation))
    keep_consensus = set(range(1, len(keep_sa) + 1))
    seen = collections.defaultdict(int)
    with open(derived) as handle:
        for row in csv.DictReader(handle):
            if row["pfam"] not in families or int(row["fold"]) not in splits:
                continue
            draw = int(row["draw"])
            if row["method"] == "SA":
                if draw not in keep_sa:
                    continue
                arm, chain = "sa", row["chain"]
                observation = (draw - 1) % SAMPLES_PER_CHAIN + 1
            elif row["method"] == "consensus_noise":
                if draw not in keep_consensus:
                    continue
                arm, chain, observation = "consensus", "", ""
            else:
                continue
            check(row["sequence"] and all(c in LETTER for c in row["sequence"]),
                  f"{row['pfam']} {row['method']} draw {draw}: unusable sequence")
            writer.writerow({"record_id": f"{row['pfam']}|{row['fold']}|{arm}|{draw}",
                             "sequence": row["sequence"],
                             "pfam": row["pfam"], "split": row["fold"], "arm": arm,
                             "draw": draw, "sa_chain": chain,
                             "chain_observation": observation,
                             "seed_row": "", "seed_accession": "", "ledger_id": "",
                             "length": len(row["sequence"])})
            seen[(row["pfam"], row["fold"], arm)] += 1
            counts[arm] += 1
    expected = len(keep_sa)
    for key, number in sorted(seen.items()):
        check(number == expected,
              f"{key[0]} split {key[1]} {key[2]}: {number} draws, expected {expected}")
    return expected


def build(derived, destination, panels, only, splits, allocation):
    families = roster(panels, only)
    counts = collections.Counter()
    columns = ["record_id", "sequence", "pfam", "split", "arm", "draw", "sa_chain",
               "chain_observation", "seed_row", "seed_accession", "ledger_id", "length"]
    temporary = str(destination) + ".partial"
    with open(temporary, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        per_cell = generated_arms(derived, families, splits, allocation, writer, counts)
        natural_arm(families, splits, writer, counts)

    cells = len(families) * len(splits)
    check(counts["sa"] == cells * per_cell,
          f"{counts['sa']} stochastic attention rows, expected {cells * per_cell}")
    check(counts["consensus"] == cells * per_cell,
          f"{counts['consensus']} consensus rows, expected {cells * per_cell}")
    check(counts["natural"] > 0, "no natural controls were selected")
    os.replace(temporary, destination)

    total = sum(counts.values())
    distinct = len({r["sequence"] for r in csv.DictReader(open(destination))})
    print(f"wrote {total} observations to {destination}")
    print(f"  families {len(families)}, splits {sorted(splits)}, allocation {allocation}")
    for arm in ("sa", "consensus", "natural"):
        print(f"  {arm:<10} {counts[arm]}")
    if counts["natural_same_accession"]:
        print(f"  excluded {counts['natural_same_accession']} natural controls that share "
              "their family's reference accession")
    print(f"  distinct sequences {distinct}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("derived", help="the CSV derive_structural_inputs.py wrote")
    parser.add_argument("destination", help="manifest to write")
    parser.add_argument("--panel", action="append", default=[],
                        help="decision group to include, repeatable; default main")
    parser.add_argument("--family", action="append", default=[],
                        help="restrict to one family, repeatable")
    parser.add_argument("--split", action="append", type=int, default=[],
                        help="restrict to one split, repeatable; default all five")
    parser.add_argument("--allocation", choices=sorted(ALLOCATIONS), default="reduced")
    args = parser.parse_args()
    build(args.derived, args.destination, tuple(args.panel or ["main"]),
          args.family, set(args.split or range(1, 6)), args.allocation)

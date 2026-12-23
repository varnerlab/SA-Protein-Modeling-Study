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
CHECKSUMS = OUT / "intact/checksums.csv"
DECISIONS = OUT / "structure-inventory/review/decisions.csv"


def pin_release():
    """Require the ledger and the FASTA to be the files the intact release published.

    Building the expected population from the ledger protects against a domain missing from
    the FASTA, but not against a row removed from the ledger, which simply redefines what is
    expected. The release records a digest for both files, so both are pinned here.
    """
    with open(CHECKSUMS, newline="") as handle:
        recorded = {r["file"]: r["sha256"] for r in csv.DictReader(handle)}
    for path in (LEDGER, FASTA):
        key = str(path).split("SA-Protein-Modeling-Study/", 1)[-1]
        check(key in recorded, f"{key} is not listed in the release checksums")
        digest = hashlib.sha256(open(path, "rb").read()).hexdigest()
        check(digest == recorded[key],
              f"{key} does not match the digest the intact release published, so the "
              "population this manifest expects is not the one that was verified")


def read_fasta(path):
    """Read the intact release, which stores one whole domain per record.

    A repeated header used to overwrite the earlier record silently, and the uniqueness test
    that followed then compared a dictionary against itself and always passed, so a duplicate
    header could replace a domain's sequence unnoticed.
    """
    records, order, name = {}, [], None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
            order.append(name)
            records[name] = []
        elif name:
            records[name].append(line)
    check(len(order) == len(set(order)),
          "the intact release repeats a record header, so one domain would replace another")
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

    The ledger drives this, not the FASTA. Iterating the FASTA meant a ledger row with no
    FASTA record simply never appeared, so deleting a domain removed it from the comparison
    without failing anything: dropping PF07814 seed row 32 left a manifest of 437 that passed
    every check, and also removed the longest input. The expected identifiers are built from
    the ledger first and the emitted set must equal them exactly.

    A domain that comes from the same accession as its family's reference is left out. The
    analysis plan asks for that, and reference_budget.py applies the same rule, because
    scoring a control against a structure solved from its own source compares a sequence with
    itself rather than with an independent domain. Three such controls exist, all in the
    sensitivity panel.
    """
    pin_release()
    sequences = read_fasta(FASTA)
    ledger = list(csv.DictReader(open(LEDGER)))
    identifiers = [r["id"] for r in ledger]
    check(len(identifiers) == len(set(identifiers)), "the ledger holds a duplicate identifier")
    expected, rows = set(), []
    for row in ledger:
        if row["pfam"] not in families or row["eligible"] != "1":
            continue
        if int(row["fold"]) not in splits:
            continue
        reference = families[row["pfam"]]["accession"]
        if reference and row["source"] == reference:
            counts["natural_same_accession"] += 1
            continue
        expected.add(row["id"])
        rows.append(row)

    missing = sorted(expected - set(sequences))
    check(not missing,
          f"{len(missing)} eligible domains are in the ledger but absent from the intact "
          f"release, so the comparison would quietly lose them: {missing[:5]}")

    emitted = set()
    for row in sorted(rows, key=lambda r: r["id"]):
        sequence = sequences[row["id"]]

        # The ledger's digest is what makes a shortened control detectable -
        digest = hashlib.sha256(sequence.encode()).hexdigest()
        check(digest == row["sha256"],
              f"{row['id']}: sequence does not match its recorded digest, so the intact "
              "release and this manifest disagree about the domain")
        check(len(sequence) == int(row["length"]),
              f"{row['id']}: {len(sequence)} residues against {row['length']} recorded")
        check(all(c in LETTER for c in sequence),
              f"{row['id']}: a residue outside the 20 standard letters")
        writer.writerow({"record_id": f"{row['pfam']}|{row['fold']}|natural|{row['index']}",
                         "sequence": sequence,
                         "expected_clean_sha256": digest,
                         "pfam": row["pfam"], "split": row["fold"], "arm": "natural",
                         "draw": "", "sa_chain": "", "chain_observation": "",
                         "seed_row": row["index"],
                         # fold.py writes its own "source" column, so the accession cannot
                         # travel under that name.
                         "seed_accession": row["source"],
                         "ledger_id": row["id"], "length": len(sequence)})
        emitted.add(row["id"])
        counts["natural"] += 1
    check(emitted == expected,
          f"emitted {len(emitted)} natural controls against {len(expected)} expected")


def generated_arms(derived, families, splits, allocation, writer, counts):
    """Emit the stochastic attention and consensus draws the allocation selects."""
    keep_sa = set(sa_draws(allocation))
    keep_consensus = set(range(1, len(keep_sa) + 1))
    seen = collections.defaultdict(int)
    chosen = collections.defaultdict(set)
    with open(derived) as handle:
        for row in csv.DictReader(handle):
            if row["pfam"] not in families or int(row["fold"]) not in splits:
                continue
            draw = int(row["draw"])
            if row["method"] == "SA":
                if draw not in keep_sa:
                    continue
                arm, chain = "sa", row["chain"]
            elif row["method"] == "consensus_noise":
                if draw not in keep_consensus:
                    continue
                arm, chain = "consensus", row["chain"]
            else:
                continue
            observation = (draw - 1) % SAMPLES_PER_CHAIN + 1 if arm == "sa" else ""
            # The derived row carries four facts about one draw, and nothing so far has
            # required them to agree. Setting a chain to 30 on draw 1, or shortening the
            # sequence while leaving aligned and length untouched, passed every earlier check
            # and would have folded a sequence filed under the wrong chain.
            where = f"{row['pfam']} split {row['fold']} {row['method']} draw {draw}"
            check(row["sequence"] and all(c in LETTER for c in row["sequence"]),
                  f"{where}: unusable sequence")
            check(row["sequence"] == row["aligned"].replace("-", ""),
                  f"{where}: the sequence is not the aligned draw without its gaps")
            check(int(row["length"]) == len(row["sequence"]),
                  f"{where}: recorded length {row['length']} against "
                  f"{len(row['sequence'])} residues")
            # Both tests read the chain the derived file supplied. Testing a value this
            # function had just assigned asserted nothing: the consensus branch set the chain
            # empty and then checked it was empty, and the observation was checked against
            # the expression that produced it.
            if arm == "sa":
                check(chain.isdigit() and int(chain) == (draw - 1) // SAMPLES_PER_CHAIN + 1,
                      f"{where}: the file records chain {chain!r}, which does not follow "
                      "from the draw index")
            else:
                check(chain == "",
                      f"{where}: the file records chain {chain!r} on an arm that runs no "
                      "chains")
            writer.writerow({"record_id": f"{row['pfam']}|{row['fold']}|{arm}|{draw}",
                             "sequence": row["sequence"],
                             "expected_clean_sha256":
                                 hashlib.sha256(row["sequence"].encode()).hexdigest(),
                             "pfam": row["pfam"], "split": row["fold"], "arm": arm,
                             "draw": draw, "sa_chain": chain,
                             "chain_observation": observation,
                             "seed_row": "", "seed_accession": "", "ledger_id": "",
                             "length": len(row["sequence"])})
            seen[(row["pfam"], row["fold"], arm)] += 1
            chosen[(row["pfam"], row["fold"], arm)].add(draw)
            counts[arm] += 1
    expected = len(keep_sa)
    for key, number in sorted(seen.items()):
        check(number == expected,
              f"{key[0]} split {key[1]} {key[2]}: {number} draws, expected {expected}")

    # Every family and split must contribute both arms, so a family missing from the derived
    # file is an error rather than a quietly smaller manifest.
    wanted = {(pfam, str(split), arm) for pfam in families for split in splits
              for arm in ("sa", "consensus")}
    check(set(seen) == wanted,
          f"missing from the derived file: {sorted(wanted - set(seen))[:5]}")
    for key, indices in sorted(chosen.items()):
        want = keep_sa if key[2] == "sa" else keep_consensus
        check(indices == want,
              f"{key[0]} split {key[1]} {key[2]}: the selected draws are not the allocation")
    return expected


def build(derived, destination, panels, only, splits, allocation):
    families = roster(panels, only)
    counts = collections.Counter()
    columns = ["record_id", "sequence", "expected_clean_sha256", "pfam", "split", "arm",
               "draw", "sa_chain", "chain_observation", "seed_row", "seed_accession",
               "ledger_id", "length"]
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

"""Select and crop the experimental reference coordinates the structural comparison scores.

The inventory decided which entry and chain each family uses. It counted observed positions;
it did not choose a coordinate to score, and four details make that choice easy to get wrong
in ways that still produce a plausible structure.

Alternate coordinates. A position can carry more than one alpha carbon. Across PF01394's five
domain intervals the reference holds 191 alpha-carbon records for 186 positions, with
alternates at label positions 156, 222, 277, 307 and 315; the whole chain holds 368 records
for 358 positions, the other five alternates falling outside the intervals. Taking whichever
record appears first makes the result depend on file order, so this module takes the highest
positive occupancy and breaks a tie on the alternate-location identifier. PF07978 needs the
tie rule for a different reason: its position 99 carries three alternates.

Chain identifiers that look like missing values. PF04280's label chain is the two-letter
string NA and its author chain is a lowercase d. Anything that coerces NA to a missing value,
or compares chains case-insensitively, selects the wrong chain or none. This module reads
with the csv module, which never coerces, and compares case-sensitively.

Rejected candidates. intervals.csv records every entry that was examined, not only the one
chosen, and a family can hold several. Joining on family alone can select a rejected
candidate, so the join here uses entry, both chain identifiers, model and interval together.

Modified polymer positions. Residues such as selenomethionine appear as HETATM records inside
the polymer. They are part of the domain and are kept.
"""

import argparse
import csv
import gzip
import hashlib
import json
import math
import os

from census import OUT, check

INVENTORY = OUT / "structure-inventory"
DECISIONS = INVENTORY / "review/decisions.csv"
INTERVALS = INVENTORY / "intervals.csv"
OBSERVED = INVENTORY / "sources/observations.json.gz"

# The join key. Every field is compared as a case-sensitive string. The interval index is
# deliberately absent: a repeat family holds one row per copy of the domain in the chosen
# chain, and all of them are scored. decisions.csv records how many to expect.
KEY = ("pdb", "auth_chain", "label_chain", "model")
FIELDS = ("label_asym_id", "auth_asym_id", "label_seq_id", "auth_seq_id", "pdbx_PDB_ins_code",
          "pdbx_PDB_model_num", "label_atom_id", "label_alt_id", "type_symbol", "occupancy",
          "group_PDB", "Cartn_x", "Cartn_y", "Cartn_z")

# The field order and filters reference_extract.py used when it screened these files. The
# digest it recorded only reproduces under exactly this tuple, so it is kept separate from
# the fields this module needs for its own selection.
INVENTORY_FIELDS = ("label_asym_id", "auth_asym_id", "label_seq_id", "label_entity_id",
                    "auth_seq_id", "pdbx_PDB_ins_code", "pdbx_PDB_model_num", "label_atom_id",
                    "type_symbol", "occupancy", "group_PDB", "Cartn_x", "Cartn_y", "Cartn_z")


def inventory_digest(data):
    """Recompute the digest the inventory recorded, to prove this is the same deposition."""
    columns = [data["_atom_site." + f] for f in INVENTORY_FIELDS]
    digest = hashlib.sha256()
    for row in zip(*columns, strict=True):
        model, occupancy, element, seq = row[6], row[9], row[8], row[2]
        if model != "1" or float(occupancy) <= 0 or seq in (".", "?") or element != "C":
            continue
        digest.update(("\t".join(row) + "\n").encode())
    return digest.hexdigest()


def read_rows(path):
    """Read a table without coercing any value, so the chain named NA survives."""
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle))
    check(rows, f"{path} is empty")
    return rows


def selected(pfam):
    """Return the decision and every domain interval it covers, in index order."""
    decisions = {r["pfam"]: r for r in read_rows(DECISIONS)}
    check(pfam in decisions, f"{pfam} is not in the decision table")
    decision = decisions[pfam]
    check(decision["pdb"], f"{pfam} has no reference, so it carries no reference score")

    matches = [r for r in read_rows(INTERVALS)
               if r["pfam"] == pfam and all(r[k] == decision[k] for k in KEY)]
    check(matches,
          f"{pfam}: no interval row matches the decision on {list(KEY)}")
    expected = int(decision["intervals"])
    check(len(matches) == expected,
          f"{pfam}: {len(matches)} interval rows against {expected} recorded in the decision "
          "table. intervals.csv also records rejected candidates, so the join must use the "
          "entry, both chain identifiers and the model together")
    matches.sort(key=lambda r: int(r["interval"]))
    check([r["interval"] for r in matches] == [str(i) for i in range(1, expected + 1)],
          f"{pfam}: interval indices are not 1 to {expected}")
    return decision, matches


def inventory_record(pfam, entry, auth_chain):
    """The summary the inventory kept, used to prove a downloaded file is the same one."""
    with gzip.open(OBSERVED) as handle:
        data = json.load(handle)
    check(pfam in data, f"{pfam} has no recorded observations")
    key = f"{entry}/{auth_chain}"
    check(key in data[pfam], f"{pfam}: no recorded observations for {key}")
    return data[pfam][key]


def alpha_carbons(path, label_chain, auth_chain):
    """One alpha carbon per polymer position of the selected chain in model 1.

    Alternates are resolved by occupancy, then by alternate-location identifier, so the choice
    does not depend on the order records appear in the file.
    """
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict

    data = MMCIF2Dict(str(path))
    columns = []
    for field in FIELDS:
        name = "_atom_site." + field
        check(name in data, f"{path}: {name} is absent")
        columns.append(data[name])

    best, total = {}, [0]
    for row in zip(*columns, strict=True):
        (label, auth, seq, auth_seq, insert, model, atom, alt,
         element, occupancy, record, x, y, z) = row
        if label != label_chain or auth != auth_chain:
            continue
        if model != "1" or atom != "CA" or element != "C":
            continue
        if seq in (".", "?"):
            continue
        value = float(occupancy)
        if value <= 0:
            continue
        check(all(math.isfinite(float(c)) for c in (x, y, z)),
              f"{path}: a non-finite coordinate at position {seq}")
        check(record in ("ATOM", "HETATM"), f"{path}: unexpected record {record}")
        index = int(seq)

        # Highest occupancy wins; a tie falls to the alternate-location identifier, which is
        # a fixed rule rather than file order.
        rank = (value, "" if alt in (".", "?") else alt)
        if index not in best or rank > best[index][0]:
            best[index] = (rank, dict(label_seq=index, auth_seq=auth_seq,
                                      insert="" if insert in (".", "?") else insert,
                                      x=float(x), y=float(y), z=float(z),
                                      modified=record == "HETATM"))
        total[0] += 1

    check(best, f"{path}: no alpha carbons for label chain {label_chain}")
    return [best[i][1] for i in sorted(best)], total[0], inventory_digest(data)


def check_boundaries(pfam, decision, intervals, record):
    """Require the interval boundaries to be the ones the inventory mapped.

    The atom digest covers the chain's records, so it is unchanged by a wrong crop: shifting
    an interval by one position still reads the same file, still passes every digest and
    still returns the expected number of positions. The boundaries themselves are recorded in
    the inventory's mappings, so they are compared here.
    """
    maps = sorted(record["maps"], key=lambda m: m["start"]["residue_number"])
    check(len(maps) == len(intervals),
          f"{pfam}: {len(maps)} mapped segments against {len(intervals)} interval rows")
    for mapping, interval in zip(maps, intervals, strict=True):
        check(mapping["struct_asym_id"] == decision["label_chain"],
              f"{pfam}: a mapped segment lies on chain {mapping['struct_asym_id']}, "
              f"not {decision['label_chain']}")
        start = mapping["start"]["residue_number"]
        end = mapping["end"]["residue_number"]
        check((start, end) == (int(interval["label_start"]), int(interval["label_end"])),
              f"{pfam} interval {interval['interval']}: boundaries "
              f"{interval['label_start']}-{interval['label_end']} against {start}-{end} "
              "in the inventory's mapping")
        check(int(interval["span"]) == end - start + 1,
              f"{pfam} interval {interval['interval']}: span {interval['span']} against "
              f"{end - start + 1} positions between the boundaries")


def resolved_digest(atoms):
    """Checksum the coordinates actually chosen.

    The inventory's digest covers the records in the file, not the choice made among
    alternates at a position, because the alternate-location identifier is not one of its
    fields. Swapping two alternates would leave that digest unchanged while changing the
    structure scored, so the resolved coordinates carry their own checksum. Fourteen tied
    positions exist across five main-panel families.
    """
    digest = hashlib.sha256()
    for atom in atoms:
        digest.update(f"{atom['label_seq']}\t{atom['insert']}\t{atom['x']:.3f}\t"
                      f"{atom['y']:.3f}\t{atom['z']:.3f}\t{int(atom['modified'])}\n".encode())
    return digest.hexdigest()


def crop(atoms, start, end):
    """Keep the mapped domain interval, by label numbering."""
    kept = [a for a in atoms if start <= a["label_seq"] <= end]
    check(kept, f"no observed positions between label positions {start} and {end}")
    return kept


def write_pdb(atoms, path):
    """Write alpha carbons for TM-align, which reads a plain coordinate file."""
    temporary = path + ".partial"
    with open(temporary, "w") as handle:
        for serial, atom in enumerate(atoms, start=1):
            handle.write(
                f"ATOM  {serial:>5} "
                f" CA  GLY A{atom['label_seq']:>4}{atom['insert'] or ' '}   "
                f"{atom['x']:>8.3f}{atom['y']:>8.3f}{atom['z']:>8.3f}"
                f"{1.0:>6.2f}{0.0:>6.2f}\n")
        handle.write("END\n")
    os.replace(temporary, path)


def extract(pfam, cif, destination):
    decision, intervals = selected(pfam)
    record = inventory_record(pfam, decision["pdb"], decision["auth_chain"])
    atoms, total, digest = alpha_carbons(cif, decision["label_chain"], decision["auth_chain"])

    # The inventory keys its outer entry by author chain and its inner chains by label chain,
    # so looking the digest up by author chain finds it only when the two happen to agree.
    chains = record.get("chains", {})
    label = decision["label_chain"]
    check(label in chains,
          f"{pfam}: the inventory recorded no chain {label}, only {sorted(chains)}")
    expected = chains[label].get("atom_rows_sha256")
    check(expected,
          f"{pfam}: the inventory recorded no atom digest for chain {label}, so this "
          "download cannot be shown to be the deposition that was screened")
    check(digest == expected,
          f"{pfam}: the coordinate file does not match the one the inventory screened, "
          "so the deposition has changed since the reference was chosen")

    check_boundaries(pfam, decision, intervals, record)
    print(f"{pfam}  {decision['pdb']} auth {decision['auth_chain']} label "
          f"{decision['label_chain']}  {len(atoms)} observed positions, "
          f"{total - len(atoms)} alternates resolved")
    written = []
    for interval in intervals:
        start, end = int(interval["label_start"]), int(interval["label_end"])
        kept = crop(atoms, start, end)
        modified = sum(1 for a in kept if a["modified"])
        check(str(len(kept)) == interval["observed_ca"],
              f"{pfam} interval {interval['interval']}: cropped {len(kept)} positions "
              f"against {interval['observed_ca']} recorded")
        path = destination
        if len(intervals) > 1:
            stem, extension = os.path.splitext(destination)
            path = f"{stem}_interval{interval['interval']}{extension}"
        write_pdb(kept, path)
        written.append((path, resolved_digest(kept)))
        print(f"    interval {interval['interval']}: {len(kept)} positions, "
              f"{modified} modified, coordinates {resolved_digest(kept)[:16]} -> {path}")
    return written


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pfam")
    parser.add_argument("cif", help="the mmCIF file for the selected entry")
    parser.add_argument("destination", help="alpha-carbon PDB to write")
    args = parser.parse_args()
    extract(args.pfam, args.cif, args.destination)

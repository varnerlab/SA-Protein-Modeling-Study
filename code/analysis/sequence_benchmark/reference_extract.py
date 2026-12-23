"""Reduce public coordinate lookups to domain boundaries and per-chain observation masks."""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from reference_api import INTERPRO, MAPPING, chain_maps, paths
from reference_sources import DATA, candidates, check, digest, panel, save, table
from reference_followup import screen


def observed(path, r, asym):
    data = MMCIF2Dict(str(path))
    check(data["_entry.id"][0].lower() == r["pdb"] and r["method"] in data["_exptl.method"], path)
    fields = ("label_asym_id", "auth_asym_id", "label_seq_id", "label_entity_id", "auth_seq_id",
              "pdbx_PDB_ins_code", "pdbx_PDB_model_num", "label_atom_id", "type_symbol", "occupancy",
              "group_PDB", "Cartn_x", "Cartn_y", "Cartn_z")
    positions, hetero = {}, set()
    atoms = hashlib.sha256()
    for row in zip(*(data["_atom_site." + field] for field in fields), strict=True):
        label, auth, seq, entity, number, insert, model, atom, element, occupancy, record, *xyz = row
        check(label == asym and auth == r["auth_chain"] and atom == "CA", path)
        if model != "1" or float(occupancy) <= 0 or seq in (".", "?") or element != "C":
            continue
        check(all(math.isfinite(float(c)) for c in xyz), path)
        index = int(seq)
        key = (int(entity), number + (insert if insert not in ("?", ".") else ""))
        check(positions.setdefault(index, key) == key, (path, seq))
        if record == "HETATM":
            hetero.add(index)
        atoms.update(("\t".join(row) + "\n").encode())
    check(positions, path)
    return dict(cif_sha256=digest(path), atom_rows_sha256=atoms.hexdigest(),
                positions=sorted(positions), modified=sorted(hetero),
                entities=sorted({v[0] for v in positions.values()}),
                author_ids={str(i): positions[i][1] for i in sorted(positions)})


def fragments(info):
    summaries = []
    for item in info.get("results", []):
        for chain in item["entries"]:
            def span(key):
                return [(f["start"], f["end"]) for region in chain[key] for f in region["fragments"]]
            summaries.append(dict(pdb=item["metadata"]["accession"], chain=chain["chain"],
                                  protein=span("entry_protein_locations"), structure=span("entry_structure_locations")))
    return summaries


def extract(folder, follow):
    families, _ = panel()
    choices = candidates()
    result = {}
    for pf in sorted(families):
        if pf not in choices:
            file = folder / (pf + ".json")
            if not file.exists():
                print("missing InterPro", pf)
                continue
            info = json.loads(file.read_bytes())
            result[pf] = dict(url=INTERPRO.format(pf), status=info.get("status", 200), fragments=fragments(info),
                              count=0 if info.get("status") == 204 else info["count"],
                              examples=[x["metadata"]["accession"] for x in info.get("results", [])])
            continue
        result[pf] = {}
        extra = [x for x in follow if x["pfam"] == pf and x["possible"]]
        for r in choices[pf] + extra:
            pdb = r["pdb"]
            json_path = folder / (pdb + ".json")
            if not json_path.is_file():
                continue
            maps = chain_maps(folder, r)
            record = dict(url=MAPPING.format(pdb), map_sha256=digest(json_path), maps=maps, chains={})
            for asym in {m["struct_asym_id"] for m in maps}:
                path, url = paths(folder, pdb, asym)
                if path.is_file():
                    record["chains"][asym] = dict(url=url, **observed(path, r, asym))
            if not maps or record["chains"]:
                result[pf][pdb + "/" + r["auth_chain"]] = record
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    follow = screen(args.folder)
    save(DATA / "followup.csv", table(follow), args.create)
    records = extract(args.folder, follow)
    check(len(records) == 120 and all(records.values()), "missing public responses")
    data = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    cache = DATA / "observations.json.gz"
    if args.create and not cache.exists():
        save(cache, gzip.compress(data, mtime=0), True)
    check(gzip.decompress(cache.read_bytes()) == data, cache)
    print(len(records), "families verified")

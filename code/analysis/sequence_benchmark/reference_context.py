"""Compare the reference roster with RCSB header metadata and retain only audit fields."""

import argparse
import gzip
import json
from collections import Counter
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from reference_headers import URL, selected
from reference_release import DECISION
from reference_sources import DATA, REPORT, check, digest, read, save, table


def records(data, group, fields):
    return zip(*(data.get("_" + group + "." + name, []) for name in fields.split()), strict=True)


def extract(folder):
    lookup = json.loads(gzip.decompress((DATA / "observations.json.gz").read_bytes()))
    rows = []
    for r in selected():
        pf, pdb, auth, label, acc = (r[k] for k in ["pfam", "pdb", "auth_chain", "label_chain", "accession"])
        file = folder / (pdb + ".cif")
        data = MMCIF2Dict(str(file))
        check(data["_entry.id"][0].lower() == pdb and r["method"] in data["_exptl.method"], pf)
        info = lookup[pf][pdb + "/" + auth]
        chain = info["chains"][label]
        entity = str(chain["entities"][0])
        check((label, entity) in records(data, "struct_asym", "id entity_id"), pf)
        desc = dict(records(data, "entity", "id pdbx_description"))[entity]
        method = r["method"]
        res_key = "_refine.ls_d_res_high" if method == "X-RAY DIFFRACTION" else "_em_3d_reconstruction.resolution"
        reported = [float(x) for x in data.get(res_key, []) if x not in ("?", ".")]
        ensemble = data.get("_pdbx_nmr_ensemble.conformers_submitted_total_number", [""])[0]
        representative = data.get("_pdbx_nmr_representative.conformer_id", [""])[0]
        source = list(records(data, "struct_ref_seq",
                              "pdbx_strand_id pdbx_db_accession seq_align_beg seq_align_end db_align_beg db_align_end"))
        source = [(ac, int(lo), int(hi), int(a), int(b)) for name, ac, lo, hi, a, b in source if name == auth]
        # Reconcile label numbering against the deposited polymer table for each annotated position.
        scheme = {}
        for asym, strand, ent, seq, author, code in records(data, "pdbx_poly_seq_scheme",
                                                          "asym_id pdb_strand_id entity_id seq_id pdb_seq_num pdb_ins_code"):
            if asym == label:
                check(strand == auth and ent == entity, pf)
                scheme[int(seq)] = author + (code if code not in ("?", ".") else "")
        domain = {i for m in info["maps"] for i in range(m["start"]["residue_number"],
                                                         m["end"]["residue_number"] + 1)}
        check(domain <= set(scheme), (pf, "unmapped label"))
        observed = domain.intersection(chain["positions"])
        different = [x for x in observed if scheme[x] != chain["author_ids"][str(x)]]
        absent = {int(i) for model, asym, i in records(data, "pdbx_unobs_or_zero_occ_residues",
                                                     "PDB_model_num label_asym_id label_seq_id")
                  if model == "1" and asym == label and i.isdigit()}
        # Differences within mapped intervals are retained as audit flags, independent of prediction scores.
        edits = Counter(note.lower() for strand, pos, note in records(
            data, "struct_ref_seq_dif", "pdbx_pdb_strand_id seq_num details")
                        if strand == auth and pos.isdigit() and int(pos) in domain)
        matched = {i for ac, lo, hi, _, _ in source if ac == acc for i in range(lo, hi + 1)}
        rows.append(dict(pfam=pf, pdb=pdb, auth_chain=auth, label_chain=label, entity=entity,
                         description=" ".join(desc.split()), accession=acc, header_accessions=" ".join(sorted({x[0] for x in source})),
                         label_count=len(domain), ca_count=len(observed), header_accession_ca=len(observed & matched),
                         author_mismatches=len(different), absent_conflicts=len(observed & absent),
                         header_missing=len(absent & domain), method=method, resolution=r["resolution"],
                         header_resolution=" ".join(map(str, reported)), conformers=ensemble, representative=representative,
                         differences=" | ".join(f"{note} ({n})" for note, n in sorted(edits.items())),
                         source_url=URL.format(pdb), header_sha256=digest(file)))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    rows = extract(args.folder)
    save(DECISION / "headers.csv", table(rows), args.create)
    print(len(rows), "headers checked")

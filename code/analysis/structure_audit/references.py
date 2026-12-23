"""Check the hand-selected domain manifest against fixed public annotation and coordinate snapshots."""

import csv
import json
from hashlib import sha256
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict

ROOT = Path(__file__).resolve().parents[3]
SV = ROOT / "code/structure-validation"
OUT = ROOT / "reviews/evidence-audit/structure"
SRC = OUT / "sources"
DOM = OUT / "domains"
TM = SV / "bin/TMalign"
HISTORY = OUT.parent / "data/historical_observations.csv"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open() as fp:
        return list(csv.DictReader(fp))


def save(name, rows):
    target = OUT / (name + ".csv")
    with target.with_suffix(".tmp").open("w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    target.with_suffix(".tmp").replace(target)


def snapshot(name):
    return json.loads((SRC/name).read_text())


def audit_mapping(r, cif):
    pdb = r["pdb"].lower()
    auth, label = r["auth"], r["label"]
    bounds = int(r["first"]), int(r["last"])
    pf = snapshot(pdb+"-pfam.json")[pdb]["Pfam"]
    links = set(zip(cif["_struct_ref_seq.pdbx_strand_id"], cif["_struct_ref_seq.pdbx_db_accession"]))
    check((auth, r["uniprot"]) in links, (pdb, links))
    if pdb == "1pin":
        check("PF00397" not in pf, "Revisit fallback")
        mapping = snapshot("1pin-uniprot.json")[pdb]["UniProt"]["Q13526"]["mappings"][0]
        check((mapping["chain_id"], mapping["struct_asym_id"], mapping["identity"],
               mapping["unp_start"], mapping["unp_end"]) == (auth, label, 1, 1, 163), mapping)
        if r["analysis"] == "primary":
            hit, = [h for h in snapshot("1pin-pfam-uniprot.json")["results"]
                    if h["metadata"]["accession"] == r["pfam"]]
            protein, = hit["proteins"]
            fragment, = protein["entry_protein_locations"][0]["fragments"]
            check(protein["accession"].upper() == r["uniprot"] and
                  (fragment["start"], fragment["end"]) == bounds, fragment)
            return
        if r["analysis"] == "uniprot":
            ww, = [h for h in snapshot("Q13526.json")["features"]
                   if h["type"] == "Domain" and h["description"] == "WW"]
            check(tuple(ww["location"][k]["value"] for k in ("start", "end")) == bounds, ww)
            return
        mappings = snapshot("1pin-cath.json")[pdb]["CATH"]["2.20.70.10"]["mappings"]
    else:
        mappings = pf[r["pfam"]]["mappings"]
    candidates = [(m["chain_id"], m["struct_asym_id"], m["start"]["author_residue_number"],
                   m["end"]["author_residue_number"]) for m in mappings]
    check((auth, label, *bounds) in candidates, (pdb, candidates))


def crop(r, cif):
    fields = ("group_PDB pdbx_PDB_model_num auth_asym_id label_asym_id auth_seq_id label_seq_id "
              "pdbx_PDB_ins_code label_alt_id label_comp_id label_atom_id type_symbol "
              "Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv").split()
    first, last = int(r["first"]), int(r["last"])
    atoms, ca, labels = [], [], []
    for record in zip(*(cif["_atom_site."+f] for f in fields), strict=True):
        tag, model, auth, label, seq, num, ins, alt, aa, name, symbol, x, y, z, occ, b = record
        if (model, auth, label) != (r["model"], r["auth"], r["label"]) or num == ".":
            continue
        index = int(seq)
        if not first <= index <= last:
            continue
        # 1BPI contains alternative side-chain coordinates, with one Cα at every position.
        if alt == "B" and r["pdb"] == "1BPI" and name != "CA":
            continue
        check(ins in ("?", ".") and alt in (".", "A"), (r, seq, ins, alt))
        if tag == "HETATM":
            check((r["pdb"], index, aa) == ("1ATP", 197, "TPO"), (r, index, aa))
            if r["analysis"] == "omit197" or name in ("P", "O1P", "O2P", "O3P"):
                continue
            aa = "THR"
        if name == "CA":
            ca.append(index)
            labels.append(int(num))
        atom = name if len(name) == 4 or name[0].isdigit() else " "+name
        atoms.append(f"ATOM  {len(atoms)+1:5d} {atom:4} {aa:>3} {auth}{index:4d}    "
                     f"{float(x):8.3f}{float(y):8.3f}{float(z):8.3f}{float(occ):6.2f}{float(b):6.2f}"
                     f"          {symbol:>2}\n")
    expected = set(range(first, last+1))
    if r["analysis"] == "omit197":
        expected.remove(197)
    if r["analysis"] == "uniprot":
        expected.remove(5)
    check(ca == sorted(expected), (r, "unexpected missing or repeated residues", expected-set(ca)))
    if r["pdb"] == "1PIN":
        check(ca == labels, "WW numbering")
    # Compare each retained Cα position to the archived author-chain extraction.
    key = r["pdb"]+"_"+r["auth"]
    if r["model"] == "1":
        cached = SV/"data"/r["pfam"]/"reference"/(key+".pdb")
        lookup = {int(line[22:26]): line[30:54] for line in cached.read_text().splitlines()
                  if line.startswith("ATOM") and line[12:16].strip() == "CA"}
        for line in atoms:
            if line[12:16].strip() == "CA":
                i = int(line[22:26])
                if key == "1ATP_E" and i == 197:
                    check(i not in lookup, "TPO already included")
                else:
                    check(lookup[i] == line[30:54], (r, i, "coordinate mismatch"))
    dest = DOM / f"{key}_{r['analysis']}_{r['repeat']}_m{r['model']}.pdb"
    dest.write_text("".join(atoms)+"TER\nEND\n")
    rev = "_pdbx_audit_revision_history."
    version = ".".join(cif[rev+k+"_revision"][-1] for k in ("major", "minor"))
    return dict(**r, observed=len(ca), observed_auth=" ".join(map(str, ca)),
                label_first=labels[0], label_last=labels[-1], pdb_revision=version,
                pdb_revision_date=cif[rev+"revision_date"][-1],
                modification="TPO197 to THR" if key == "1ATP_E" and 197 in ca else "none",
                source_sha256=digest(SRC/(r["pdb"].lower()+".cif")),
                domain=dest.name, domain_sha256=digest(dest))


def main():
    DOM.mkdir(exist_ok=True)
    sources = read(SRC/"urls.csv")
    save("sources_v1", [dict(**r, snapshot="2026-12-22", sha256=digest(SRC/r["file"])) for r in sources])
    specs = read(OUT/"references_v1.csv")
    rows, data = [], {}
    for r in specs:
        pdb = r["pdb"]
        if pdb not in data:
            data[pdb] = MMCIF2Dict(str(SRC/(pdb.lower()+".cif")))
        cif = data[pdb]
        audit_mapping(r, cif)
        rows.append(crop(r, cif))
        if pdb == "1E4S":
            check(cif["_pdbx_nmr_representative.conformer_id"] == ["1"], "model")
            check(len(set(cif["_atom_site.pdbx_PDB_model_num"])) == 20, "ensemble")
            for model in range(2, 21):
                rows.append(crop(dict(r, model=str(model), analysis="nmr"), cif))
    check(len(data) == 8 and len(rows) == 33, "domain inventory")
    save("manifest_v1", rows)
    files = [OUT/x for x in ("references_v1.csv", "sources_v1.csv", "manifest_v1.csv", "protocol.md")]
    save("scoring_inputs", [dict(file=str(x.relative_to(ROOT)), sha256=digest(x)) for x in files+[TM, HISTORY]])
    print("Verified all eight references and", len(rows), "domain files.")


if __name__ == "__main__":
    main()

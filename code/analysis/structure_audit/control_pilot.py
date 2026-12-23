"""Check both control comparisons on the first eligible archival pair per family."""

import argparse
import json
import statistics as st
from collections import defaultdict
from pathlib import Path

from backend_check import OUT, load_model, predict, write
from controls import REPLAY, SEEDS, STANDARD, seed_records, sha
from references import ROOT, OUT as STRUCT, check, digest, read
from score import METRICS, align


def select():
    for r in read(OUT/"control_inputs.csv"):
        check(digest(ROOT/r["file"]) == r["sha256"], r["file"])
    archive = {(r["family"], r["method"], int(r["index"])): r["sequence_sha256"]
               for r in read(STRUCT/"observations.csv") if r["predictor"] == "ESMFold"}
    pairs = read(REPLAY/"pairs.csv")
    draws = []
    for family in read(SEEDS/"pfam_family_summary.csv"):
        f, pf = family["Family"], family["PfamID"]
        _, records, _ = seed_records(family)
        index, (_, _, original, stored) = next((i, r) for i, r in enumerate(records[:50], 1) if r[2] != r[3])
        check(archive[f, "Stored", index] == sha(stored), f)
        match = min((r for r in pairs if r["family"] == f and r["view"] == "within_2pp"),
                    key=lambda r: int(r["sa_row"]))
        sa, cn = int(match["sa_row"]), int(match["control_row"])
        check(abs(float(match["sa_nn"])-float(match["control_nn"])) <= 2+1e-10, f)
        lines = (SEEDS/pf/"sa_generation_sequences.fasta").read_text().split(">")[sa].splitlines()
        generation = "".join(lines[1:])
        check(archive[f, "SA generation", sa] == sha(generation), f)
        consensus = read(REPLAY/"replay"/(pf+".csv"))[cn-1]
        check(consensus["id"] == f"{pf}_control_{cn}", f)
        for method, i, seq in [("filtered", index, stored), ("intact", index, original),
                               ("SA", sa, generation), ("consensus_noise", cn, consensus["sequence"])]:
            check(set(seq) <= STANDARD, f)
            draws.append((dict(family=f, pfam=pf, method=method, index=i, length=len(seq),
                               sequence_sha256=sha(seq)), seq))
    check(len(draws) == 32, "pilot size")
    return draws


def run(draws, path):
    directory = path/"pilot"
    directory.mkdir(exist_ok=True)
    domains = defaultdict(list)
    for d in read(STRUCT/"manifest_v1.csv"):
        if d["analysis"] == "primary":
            domains[d["family"]].append(d["domain"])
    model, meta = load_model(path)
    check(meta == json.loads((path/"paired/settings.json").read_text()), "settings")
    results = []
    for r, seq in draws:
        key = r["sequence_sha256"]
        dst = directory/(key+".pdb")
        record = directory/(key+".json")
        if record.exists():
            pred = json.loads(record.read_text())
            check(pred["pdb_sha256"] == digest(dst), key)
        else:
            pred = predict(model, seq, dst)
            record.write_text(json.dumps(pred, indent=2)+"\n")
        scores = [align(dst, d) for d in domains[r["family"]]]
        check(all(s["query_length"] == r["length"] for s in scores), key)
        results.append(dict(**r, **pred, **{k: st.mean(s[k] for s in scores) for k in METRICS}))
        write("pilot_scores", results)
        print(r["family"], r["method"], round(pred["seconds"],2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", type=Path)
    args = parser.parse_args()
    draws = select()
    write("pilot_panel", [r for r, _ in draws])
    if args.model:
        run(draws, args.model)

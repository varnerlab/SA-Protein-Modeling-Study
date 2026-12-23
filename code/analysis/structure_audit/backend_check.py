"""Check a fixed sample of archived ESMFold predictions locally. No network access required."""

import argparse
import csv
import hashlib
import json
import os
import platform
import re
import statistics as st
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from Bio.SeqUtils import seq1

from references import ROOT, OUT as STRUCT, TM, check, digest, read
from score import align

OUT = STRUCT.parent/"controls"
WEIGHTS = "2ee07356b125d1e3e57503c204111fd7323347fc4735d41d3caac57c2a78e116"


def write(name, rows):
    path = OUT/(name+".csv")
    OUT.mkdir(exist_ok=True)
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", newline="") as fp:
        w = csv.DictWriter(fp, fieldnames=rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    tmp.replace(path)


def panel():
    groups, families = defaultdict(list), defaultdict(list)
    for row in read(STRUCT/"observations.csv"):
        if row["predictor"] == "ESMFold":
            groups[row["family"], row["method"]].append(row)
            families[row["family"]].append(row)
    check(len(groups) == 32 and sum(map(len, groups.values())) == 1576, "inventory")
    rules = {"low": lambda r: float(r["plddt_ca"]), "high": lambda r: -float(r["plddt_ca"]),
             "near70": lambda r: abs(float(r["plddt_ca"])-70),
             "near0.5": lambda r: abs(float(r["tm_ref"])-.5)}
    chosen = []
    for (family, method), rows in groups.items():
        seen = set()
        for i, (label, key) in enumerate(rules.items()):
            r = min((r for r in rows if r["sequence_sha256"] not in seen),
                    key=lambda r: (key(r), int(r["index"])))
            seen.add(r["sequence_sha256"])
            chosen.append(dict(r, reason=label, order=4*i+list(dict.fromkeys(k[1] for k in groups)).index(method)))
    for family, rows in families.items():
        longest = max(rows, key=lambda r: int(r["query_length"]))
        if not any(r["family"] == family and r["query_length"] == longest["query_length"] for r in chosen):
            chosen.append(dict(longest, reason="longest", order=16))
    chosen.sort(key=lambda r: (r["order"], int(r["query_length"]), int(r["observation"])))
    fields = "observation family method index reason sequence_sha256 query_length plddt_ca tm_ref tm_query file".split()
    return [{k: r[k] for k in fields} for r in chosen]


def load_model(path):
    with (path/"pytorch_model.bin").open("rb") as fp:
        check(hashlib.file_digest(fp, "sha256").hexdigest() == WEIGHTS, "weights")
    # No downloads, optional dataset readers or accelerator backends are needed for this audit.
    os.environ.update(HF_HUB_OFFLINE="1", USE_TF="0", USE_FLAX="0")
    sys.modules["pyarrow"] = None
    import torch
    import transformers
    from transformers import EsmForProteinFolding
    torch.set_num_threads(8)
    torch.set_num_interop_threads(1)
    torch.manual_seed(0)
    model, info = EsmForProteinFolding.from_pretrained(
        path, local_files_only=True, weights_only=True, dtype=torch.float32, output_loading_info=True)
    unused = {"esm.contact_head.regression.bias", "esm.contact_head.regression.weight"}
    check(set(info["missing_keys"]) == unused and not info["unexpected_keys"]
          and not info["mismatched_keys"] and not info["error_msgs"], info)
    # Only predict_contacts uses this head. Fail explicitly if folding ever tries to use it.
    model.esm.contact_head = None
    check(all(p.dtype == torch.float32 and p.device.type == "cpu" for p in model.parameters()), "precision")
    meta = dict(python=platform.python_version(), machine=platform.machine(), torch=torch.__version__,
                transformers=transformers.__version__, numpy=np.__version__, threads=torch.get_num_threads(),
                weights=WEIGHTS, config=digest(path/"config.json"), loading=info,
                cycles=model.config.esmfold_config.trunk.max_recycles)
    print(meta, flush=True)
    return model.eval(), meta


def coords(path):
    ca = [line for line in path.read_text().splitlines() if line.startswith("ATOM ") and line[12:16].strip()=="CA"]
    return "".join(seq1(line[17:20]) for line in ca), 100*st.mean(float(line[60:66]) for line in ca)


def predict(model, seq, dst):
    import torch
    from transformers.models.esm.openfold_utils import atom14_to_atom37
    start = time.perf_counter()
    with torch.no_grad():
        result = model.infer(seq)
        xyz = atom14_to_atom37(result["positions"][-1], result)
        confidence = result["plddt"][0].cpu().numpy()
        mask = result["atom37_atom_exists"][0].cpu().numpy()
        check(torch.isfinite(xyz).all() and np.all(mask[:, 1] == 1), "invalid coordinates")
        check(0 <= confidence.min() <= confidence.max() <= 1, "invalid confidence")
        pdb, = model.output_to_pdb(result)
    seconds = time.perf_counter()-start
    dst.write_text(pdb)
    observed, plddt = coords(dst)
    check(seq == observed, "output mismatch")
    np.savez_compressed(dst.with_suffix(".npz"), xyz=xyz[0].cpu().numpy(), plddt=confidence, atom_mask=mask)
    return dict(seconds=seconds, new_ca_raw=100*confidence[:, 1].mean(dtype=float),
                new_ca=plddt, pdb_sha256=digest(dst))


def compare(r, model, domains, directory, tag):
    src = ROOT/r["file"]
    seq, old = coords(src)
    check(hashlib.sha256(seq.encode()).hexdigest() == r["sequence_sha256"], src)
    check(len(seq) == int(r["query_length"]) and abs(old-float(r["plddt_ca"])) < 1e-8, src)
    dst = directory/(tag+".pdb")
    stats = predict(model, seq, dst)
    text = subprocess.check_output([TM.relative_to(ROOT), dst, r["file"]], cwd=ROOT, text=True)
    direct = float(re.search(r"TM-score=\s*([\d.]+).*?Chain_2", text).group(1))
    check(re.findall(r"Length of Chain_[12]:\s*(\d+)", text) == [str(len(seq))]*2, text)
    scores = [align(dst, d) for d in domains[r["family"]]]
    ref, query = (st.mean(s[k] for s in scores) for k in ("tm_ref", "tm_query"))
    return dict(observation=r["observation"], family=r["family"], method=r["method"], index=r["index"],
                length=len(seq), old_ca=old, **stats, delta_ca=stats["new_ca"]-old, direct=direct,
                old_ref=r["tm_ref"], new_ref=ref, delta_ref=ref-float(r["tm_ref"]),
                old_query=r["tm_query"], new_query=query, flip_ca=int((stats["new_ca"]>70)!=(old>70)),
                flip_ref=int((ref>.5)!=(float(r["tm_ref"])>.5)))


def failures(rows, n):
    # Zero error on every remaining case gives the most favorable possible completion.
    issues = []
    for field, limits in (("delta_ca", (.5, 2)), ("delta_ref", (.002, .01))):
        errors = [abs(float(r[field])) for r in rows] + [0.]*(n-len(rows))
        for p, bound in zip((.5, .95), limits):
            if np.quantile(errors, p) > bound:
                issues.append(f"{field} quantile {p}")
    if sum(float(r["direct"]) < .99 for r in rows) > .05*n:
        issues.append("direct")
    return issues


def run(path, rows, limit):
    directory = path/"paired"
    directory.mkdir(exist_ok=True)
    domains = defaultdict(list)
    for d in read(STRUCT/"manifest_v1.csv"):
        if d["analysis"] == "primary":
            domains[d["family"]].append(d["domain"])
    model, meta = load_model(path)
    info = directory/"settings.json"
    if info.exists():
        check(json.loads(info.read_text()) == meta, "changed settings")
    info.write_text(json.dumps(meta, indent=2)+"\n")
    results = []
    for i, row in enumerate(rows[:limit], 1):
        tag = "obs"+row["observation"]
        record = directory/(tag+".json")
        if record.exists():
            result = json.loads(record.read_text())
            check(result["pdb_sha256"] == digest(directory/(tag+".pdb")), tag)
            check(result["observation"] == row["observation"], tag)
        else:
            result = compare(row, model, domains, directory, tag)
            record.write_text(json.dumps(result, indent=2)+"\n")
        results.append(result)
        write("backend_pairs", results)
        print(i, row["family"], *(round(result[k], 5) for k in ["seconds","direct","delta_ref","delta_ca"]), flush=True)
        if i == 1:
            repeat = compare(row, model, domains, directory, "repeat")
            write("backend_repeat", [repeat])
            print("Repeat identical:", repeat["pdb_sha256"] == result["pdb_sha256"], flush=True)
        issues = failures(results, len(rows))
        if issues:
            print("Failed even under perfect completion:", issues)
            break


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--model", type=Path)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    rows = panel()
    write("backend_panel", rows)
    print(len(rows), "observations,", len({r["sequence_sha256"] for r in rows}), "unique inputs")
    if args.model:
        run(args.model, rows, args.limit)

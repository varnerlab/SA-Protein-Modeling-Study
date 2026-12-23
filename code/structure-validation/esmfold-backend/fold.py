"""Local ESMFold v1 batch prediction backend.

This replaces the retired ESM Atlas folding API (api.esmatlas.com, now HTTP 410) used by
run_structure_validation.jl. It loads the converted ESMFold v1 checkpoint once and folds a
manifest of sequences in a single process, so the ~11 GB of weights are read from disk one
time rather than once per sequence.

The script never writes into the archived prediction directories. Every run writes to an
output directory keyed by a hash of the backend configuration, so predictions made under
different settings cannot be confused with each other or with the archived API outputs.

Identical cleaned sequences are folded once and reused within a run. The observation table
keeps one row per requested sequence, so the original sampling multiplicity is preserved
even though the computational work is deduplicated.

Usage:
    .venv/bin/python fold.py --manifest inputs.csv --outdir predictions [--limit N]

The manifest is a CSV with at least the columns `record_id` and `sequence`. Any other
columns are copied through to the observation table.
"""

import argparse
import csv
import hashlib
import json
import os
import platform
import sys
import time

# The alphabet used by run_structure_validation.jl when it cleaned sequences for the API.
AA_ALPHABET = set("ACDEFGHIKLMNPQRSTVWY")

# Historical convention. The ESM Atlas API wrote B-factors on the 0-1 scale and
# extract_mean_plddt in run_structure_validation.jl rescales by 100 when the mean is below
# 1.5. The Transformers implementation also writes 0-1, so archived and new predictions
# share one convention. verify.py checks this rather than assuming it.
EXPECTED_BFACTOR_SCALE = "0-1"


def clean_sequence(sequence):
    """Strip gaps and non-standard characters, matching the historical cleaning rule.

    run_structure_validation.jl applied `filter(c -> c in AA_ALPHABET, uppercase(seq))`
    before every API call, so the same rule is applied here to keep the inputs comparable.
    """
    return "".join(c for c in sequence.upper() if c in AA_ALPHABET)


def sha256_text(text):
    """Return the hex SHA-256 digest of a string, used to key predictions by input."""
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sha256_file(path, chunk_bytes=1 << 20):
    """Return the hex SHA-256 digest of a file, read in chunks to bound memory use."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while True:
            chunk = handle.read(chunk_bytes)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def parse_bfactors(pdb_text):
    """Return all-atom and alpha-carbon B-factor lists from a PDB string.

    The historical analysis averaged B-factors over every ATOM record, while
    consensus_plddt_regression.py averaged over alpha carbons only. Codex measured a 5.4
    point difference between the two conventions on the same structure, so both are
    recorded here and neither is treated as the default.
    """
    all_atoms = []
    alpha_carbons = []
    for line in pdb_text.split("\n"):
        if not line.startswith("ATOM") or len(line) < 66:
            continue
        try:
            value = float(line[60:66].strip())
        except ValueError:
            continue
        all_atoms.append(value)
        if line[12:16].strip() == "CA":
            alpha_carbons.append(value)
    return all_atoms, alpha_carbons


def mean(values):
    """Return the arithmetic mean, or None for an empty list."""
    return sum(values) / len(values) if values else None


def backend_config(args, versions):
    """Assemble the configuration record that identifies this backend.

    Every field here can change a predicted structure, so the whole record is hashed and
    the digest names the output directory. Two runs that agree on this record are
    comparable; two that do not are kept apart on disk.
    """
    return {
        "model_repo": args.model,
        "model_revision": args.revision,
        "device": args.device,
        "dtype": args.dtype,
        "chunk_size": args.chunk_size,
        # None means the model uses config.max_recycles. An explicit integer N means N+1
        # trunk passes, because the first pass is counted as a recycle. Recording the
        # requested value alone is ambiguous, so the resolved pass count is stored too.
        "num_recycles_requested": args.num_recycles,
        "torch_version": versions["torch"],
        "transformers_version": versions["transformers"],
        "numpy_version": versions["numpy"],
        "python_version": versions["python"],
        "platform": versions["platform"],
    }


def config_digest(config):
    """Return a short digest of the backend configuration, used in the output path."""
    canonical = json.dumps(config, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()[:16]


def read_manifest(path):
    """Read the input manifest and return its rows as a list of dictionaries."""
    with open(path, newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise SystemExit(f"manifest {path} contains no rows")
    for column in ("record_id", "sequence"):
        if column not in rows[0]:
            raise SystemExit(f"manifest {path} is missing the {column} column")
    return rows


def load_model(args):
    """Load the ESMFold checkpoint and return the model, tokenizer and version record."""
    import numpy
    import torch
    import transformers
    from transformers import AutoTokenizer, EsmForProteinFolding

    versions = {
        "torch": torch.__version__,
        "transformers": transformers.__version__,
        "numpy": numpy.__version__,
        "python": sys.version.split()[0],
        "platform": f"{platform.system()}-{platform.release()}-{platform.machine()}",
    }

    tokenizer = AutoTokenizer.from_pretrained(args.model, revision=args.revision)
    model = EsmForProteinFolding.from_pretrained(
        args.model,
        revision=args.revision,
        dtype=getattr(torch, args.dtype),
    )
    model = model.to(args.device)
    model.eval()

    # chunk_size trades speed for peak memory in triangular attention. It does not change
    # the mathematics, but it can change floating-point summation order, so it is recorded.
    if args.chunk_size is not None:
        model.trunk.set_chunk_size(args.chunk_size)

    return model, tokenizer, versions, torch


def fold_one(model, tokenizer, torch, sequence, device, num_recycles):
    """Fold a single cleaned sequence and return its PDB text and elapsed seconds."""
    inputs = tokenizer(
        [sequence], return_tensors="pt", add_special_tokens=False, padding=False
    )
    inputs = {key: value.to(device) for key, value in inputs.items()}

    start = time.perf_counter()
    with torch.no_grad():
        outputs = model(**inputs, num_recycles=num_recycles)
    if device == "mps":
        torch.mps.synchronize()
    elif device == "cuda":
        torch.cuda.synchronize()
    elapsed = time.perf_counter() - start

    pdb_text = model.output_to_pdb(outputs)[0]
    return pdb_text, elapsed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, help="input CSV")
    parser.add_argument("--outdir", required=True, help="output directory root")
    parser.add_argument("--model", default="facebook/esmfold_v1")
    parser.add_argument(
        "--revision",
        default="75a3841ee059df2bf4d56688166c8fb459ddd97a",
        help="pinned checkpoint revision; facebook/esmfold_v1 redirects to biohub/esmfold_v1",
    )
    parser.add_argument("--device", default="cpu", choices=["cpu", "mps", "cuda"])
    parser.add_argument("--dtype", default="float32", choices=["float32", "float16", "bfloat16"])
    parser.add_argument("--chunk-size", type=int, default=None, dest="chunk_size")
    parser.add_argument(
        "--num-recycles",
        type=int,
        default=None,
        dest="num_recycles",
        help="omit to use config.max_recycles (4 trunk passes); an explicit N gives N+1 passes",
    )
    parser.add_argument("--limit", type=int, default=None, help="fold only the first N rows")
    parser.add_argument("--threads", type=int, default=None, help="torch intra-op threads")
    args = parser.parse_args()

    rows = read_manifest(args.manifest)
    if args.limit is not None:
        rows = rows[: args.limit]

    print(f"loading {args.model}@{args.revision[:8]} on {args.device}/{args.dtype}", flush=True)
    model, tokenizer, versions, torch = load_model(args)
    if args.threads is not None:
        torch.set_num_threads(args.threads)

    config = backend_config(args, versions)
    config["torch_num_threads"] = torch.get_num_threads()
    config["resolved_trunk_passes"] = (
        model.trunk.config.max_recycles if args.num_recycles is None else args.num_recycles + 1
    )
    digest = config_digest(config)

    run_dir = os.path.join(args.outdir, f"esmfold_v1_{digest}")
    pdb_dir = os.path.join(run_dir, "pdb")
    os.makedirs(pdb_dir, exist_ok=True)

    # Record the weight file digest so a silently re-downloaded checkpoint is detectable.
    try:
        from huggingface_hub import hf_hub_download

        weights = hf_hub_download(args.model, "pytorch_model.bin", revision=args.revision)
        config["weight_sha256"] = sha256_file(weights)
        config["weight_bytes"] = os.path.getsize(weights)
    except Exception as error:  # noqa: BLE001 - provenance is best effort, never fatal
        config["weight_sha256"] = f"unavailable: {type(error).__name__}"

    with open(os.path.join(run_dir, "provenance.json"), "w") as handle:
        json.dump(
            {
                "config": config,
                "config_digest": digest,
                "manifest": os.path.abspath(args.manifest),
                "manifest_sha256": sha256_file(args.manifest),
                "requested_rows": len(rows),
                "bfactor_scale_expected": EXPECTED_BFACTOR_SCALE,
                "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            },
            handle,
            indent=2,
            sort_keys=True,
        )

    passthrough = [c for c in rows[0] if c not in ("record_id", "sequence")]
    fieldnames = (
        ["record_id"]
        + passthrough
        + [
            "status",
            "raw_length",
            "clean_length",
            "clean_sha256",
            "pdb_file",
            "mean_plddt_all_atom",
            "mean_plddt_ca",
            "min_plddt_ca",
            "max_plddt_ca",
            "n_atom_records",
            "n_ca_records",
            "seconds",
            "reused",
            "failure_reason",
        ]
    )

    seen = {}
    observations = []
    for index, row in enumerate(rows, start=1):
        record_id = row["record_id"]
        raw = row["sequence"]
        clean = clean_sequence(raw)
        record = {key: row.get(key, "") for key in passthrough}
        record["record_id"] = record_id
        record["raw_length"] = len(raw)
        record["clean_length"] = len(clean)
        record["clean_sha256"] = sha256_text(clean) if clean else ""
        record["reused"] = 0
        record["failure_reason"] = ""

        if not clean:
            record["status"] = "skipped"
            record["failure_reason"] = "empty after cleaning"
            observations.append(record)
            continue

        if record["clean_sha256"] in seen:
            prior = seen[record["clean_sha256"]]
            record.update({k: prior[k] for k in (
                "status", "pdb_file", "mean_plddt_all_atom", "mean_plddt_ca",
                "min_plddt_ca", "max_plddt_ca", "n_atom_records", "n_ca_records", "seconds",
            )})
            record["reused"] = 1
            observations.append(record)
            print(f"[{index}/{len(rows)}] {record_id} reused", flush=True)
            continue

        pdb_path = os.path.join(pdb_dir, f"{record['clean_sha256'][:16]}.pdb")
        try:
            if os.path.exists(pdb_path):
                pdb_text = open(pdb_path).read()
                elapsed = 0.0
            else:
                pdb_text, elapsed = fold_one(
                    model, tokenizer, torch, clean, args.device, args.num_recycles
                )
                # Write to a temporary name first so an interrupted run cannot leave a
                # truncated PDB that a later run would treat as a finished prediction.
                with open(pdb_path + ".partial", "w") as handle:
                    handle.write(pdb_text)
                os.replace(pdb_path + ".partial", pdb_path)
        except Exception as error:  # noqa: BLE001 - one failure must not stop the batch
            record["status"] = "failed"
            record["failure_reason"] = f"{type(error).__name__}: {error}"
            observations.append(record)
            print(f"[{index}/{len(rows)}] {record_id} FAILED {error}", flush=True)
            continue

        all_atoms, alpha_carbons = parse_bfactors(pdb_text)
        record["status"] = "ok"
        record["pdb_file"] = os.path.relpath(pdb_path, run_dir)
        record["mean_plddt_all_atom"] = mean(all_atoms)
        record["mean_plddt_ca"] = mean(alpha_carbons)
        record["min_plddt_ca"] = min(alpha_carbons) if alpha_carbons else None
        record["max_plddt_ca"] = max(alpha_carbons) if alpha_carbons else None
        record["n_atom_records"] = len(all_atoms)
        record["n_ca_records"] = len(alpha_carbons)
        record["seconds"] = round(elapsed, 3)
        seen[record["clean_sha256"]] = record
        observations.append(record)
        print(
            f"[{index}/{len(rows)}] {record_id} L={len(clean)} "
            f"pLDDT(CA)={record['mean_plddt_ca']:.4f} {elapsed:.1f}s",
            flush=True,
        )

    with open(os.path.join(run_dir, "observations.csv"), "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for record in observations:
            writer.writerow(record)

    folded = sum(1 for r in observations if r["status"] == "ok" and not r["reused"])
    failed = sum(1 for r in observations if r["status"] == "failed")
    total_seconds = sum(r["seconds"] or 0 for r in observations if not r["reused"])
    print(
        f"\n{run_dir}\n"
        f"  requested {len(observations)}, folded {folded}, reused "
        f"{sum(r['reused'] for r in observations)}, failed {failed}\n"
        f"  {total_seconds:.1f}s of inference"
        + (f", {total_seconds / folded:.1f}s per prediction" if folded else ""),
        flush=True,
    )
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())

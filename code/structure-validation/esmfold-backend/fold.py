"""Local ESMFold v1 batch prediction backend.

This replaces the retired ESM Atlas folding API (api.esmatlas.com, now HTTP 410) used by
run_structure_validation.jl. It loads the converted ESMFold v1 checkpoint once and folds a
manifest of sequences in a single process, so the roughly 11 GB of weights are read from
disk one time rather than once per sequence.

Predictions are stored in a content-addressed cache keyed by the backend identity, which
includes the SHA-256 of the checkpoint weights. Each invocation writes its own run
directory holding only that run's provenance and observation table. Separating the two means
a second invocation cannot overwrite the provenance that describes an existing table, and a
re-downloaded checkpoint cannot reuse predictions made with different weights.

Every prediction is validated against the sequence that was requested before it is recorded,
whether it was folded in this run or read from the cache. A file is published to the cache
only after it validates. A run that leaves any requested observation unresolved writes no
completion marker and exits nonzero.

Usage:
    .venv/bin/python fold.py --manifest inputs.csv --outdir predictions [--limit N]

The manifest is a CSV with at least the columns `record_id` and `sequence`; `record_id` must
be unique. An optional `expected_clean_sha256` column is verified against each cleaned
sequence before anything is folded. Other columns are copied into the observation table.
"""

import argparse
import csv
import hashlib
import io
import json
import os
import platform
import sys
import time

import validate
from validate import PdbError, clean_sequence, sha256_file, sha256_text

# Both the archived API files and the Transformers backend store confidence in the B-factor
# column on the 0-1 scale. validate.plddt_points determines the scale per file from the
# maximum value and converts to points, so every confidence this script records is in points
# on the 0-100 scale. The previous version recorded raw 0-1 values under the same column
# names that the archived table used for points, a factor of 100 apart.
PLDDT_UNITS = "points on the 0-100 scale"

OBSERVATION_FIELDS = [
    "status",
    "raw_length",
    "clean_length",
    "removed_characters",
    "clean_sha256",
    "pdb_file",
    "pdb_sha256",
    "n_residues",
    "n_atom_records",
    "n_ca_records",
    "mean_plddt_all_atom_points",
    "mean_plddt_ca_points",
    "min_plddt_ca_points",
    "max_plddt_ca_points",
    "source",
    "inference_seconds",
    "cache_quarantined",
    "failure_reason",
]


def write_atomic(path, write_body):
    """Write a file through a temporary name so a crash cannot publish a partial file."""
    temporary = path + ".partial"
    with open(temporary, "w", newline="") as handle:
        write_body(handle)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(temporary, path)


def peak_rss_bytes():
    """Peak resident memory of this process, or None where it cannot be read.

    Provenance is written before the first prediction, so it cannot carry this. A review of
    the pilot had to replay a prediction to find the peak, which was 27.4 GiB, because the
    run itself recorded nothing. Recording it lets a later run be sized without replaying.
    """
    try:
        import resource
    except ImportError:
        return None
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # Linux reports kibibytes, macOS and the BSDs report bytes.
    return int(peak if sys.platform == "darwin" else peak * 1024)


def read_manifest(text, path, limit=None):
    """Parse the manifest text and check the invariants a folding run depends on.

    The text is passed in rather than read here. Hashing the file and then reopening it to
    parse leaves a gap between the two reads, and a manifest replaced inside that gap folds
    sequences the frozen digest never covered while the run reports the digest as matching.
    One read of one buffer closes it.
    """
    rows = list(csv.DictReader(io.StringIO(text)))
    if not rows:
        raise SystemExit(f"manifest {path} contains no rows")
    for column in ("record_id", "sequence"):
        if column not in rows[0]:
            raise SystemExit(f"manifest {path} is missing the {column} column")

    identifiers = [r["record_id"] for r in rows]
    if len(set(identifiers)) != len(identifiers):
        repeated = sorted({i for i in identifiers if identifiers.count(i) > 1})
        raise SystemExit(
            f"manifest {path} repeats {len(repeated)} record_id values: {repeated[:5]}"
        )
    if limit is not None:
        rows = rows[:limit]
        if not rows:
            raise SystemExit(f"--limit {limit} selects no rows from {path}")
    return rows


def preflight(rows, manifest_path):
    """Clean every sequence and verify every stated digest before the model is loaded.

    Loading the checkpoint takes minutes, so input errors are raised first. Cleaning is
    checked rather than assumed: a sequence that loses characters it was not expected to
    lose, or whose cleaned digest disagrees with the manifest, stops the run here instead of
    becoming a different and perfectly foldable protein with the original identifiers.
    """
    prepared, problems = [], []
    expects_digest = "expected_clean_sha256" in rows[0]
    verified = 0
    for row in rows:
        clean, removed = clean_sequence(row["sequence"])
        digest = sha256_text(clean) if clean else ""
        if not clean:
            problems.append(f"{row['record_id']}: empty after cleaning")
        elif expects_digest:
            # An empty value used to skip the comparison while the summary still reported
            # the digests as verified, so a manifest could be checked against nothing and
            # look checked. A column that is present must be populated on every row.
            if not row["expected_clean_sha256"]:
                problems.append(f"{row['record_id']}: no expected digest, in a manifest "
                                "that carries the column")
            elif digest != row["expected_clean_sha256"]:
                problems.append(
                    f"{row['record_id']}: cleaned digest {digest[:12]} does not match the "
                    f"manifest's {row['expected_clean_sha256'][:12]}"
                )
            else:
                verified += 1
        prepared.append({"row": row, "clean": clean, "removed": removed, "digest": digest})

    removals = {p["row"]["record_id"]: p["removed"] for p in prepared if p["removed"]}
    if removals:
        sample = list(removals.items())[:5]
        problems.append(
            f"{len(removals)} sequences lost characters during cleaning, for example "
            + "; ".join(f"{k} removed {v}" for k, v in sample)
        )
    if problems:
        raise SystemExit(
            f"manifest {manifest_path} failed preflight with {len(problems)} problems:\n  "
            + "\n  ".join(problems[:20])
        )

    distinct = len({p["digest"] for p in prepared})
    print(
        f"preflight: {len(prepared)} rows, {distinct} distinct cleaned sequences, "
        f"lengths {min(len(p['clean']) for p in prepared)}-"
        f"{max(len(p['clean']) for p in prepared)}, "
        f"digests verified: {verified if expects_digest else 'no column'}"
        f"{' of ' + str(len(prepared)) if expects_digest else ''}",
        flush=True,
    )
    return prepared


def resolve_weights(args):
    """Return the checkpoint weight digest and size, or raise if they cannot be determined.

    The digest is part of the backend identity, so it is resolved before that identity is
    hashed. Treating it as optional provenance, recorded after hashing, left the cache keyed
    on a revision string alone, so a re-downloaded or substituted checkpoint would reuse
    predictions made with different weights.
    """
    from huggingface_hub import hf_hub_download

    path = hf_hub_download(args.model, "pytorch_model.bin", revision=args.revision)
    return {"weight_sha256": sha256_file(path), "weight_bytes": os.path.getsize(path)}


def backend_config(args, versions, weights, resolved_trunk_passes, torch_threads):
    """Assemble the record that identifies this backend. Every field can change a structure."""
    return {
        "model_repo": args.model,
        "model_revision": args.revision,
        "weight_sha256": weights["weight_sha256"],
        "weight_bytes": weights["weight_bytes"],
        "device": args.device,
        "dtype": args.dtype,
        "chunk_size": args.chunk_size,
        # None means the model uses config.max_recycles. An explicit integer N means N+1
        # trunk passes, because the first pass is counted as a recycle. The resolved count is
        # recorded because the requested value alone is ambiguous.
        "num_recycles_requested": args.num_recycles,
        "resolved_trunk_passes": resolved_trunk_passes,
        "torch_num_threads": torch_threads,
        "torch_version": versions["torch"],
        "transformers_version": versions["transformers"],
        "numpy_version": versions["numpy"],
        "python_version": versions["python"],
        "platform": versions["platform"],
    }


# The fields that key the prediction cache. A difference in any of them can change a
# predicted structure, so predictions that differ in any of them are kept apart on disk.
#
# The full configuration holds four more fields: platform, numpy_version, python_version and
# torch_num_threads. They are recorded in every run's provenance and in the cache's own
# environment list, but they do not key the cache. Folding the same sequence under two and
# eight threads produced byte-identical files, and that digest also matches the one produced
# before this script was rewritten, so the thread count demonstrably does not change the
# output. Keying on these fields instead would discard days of completed work whenever an
# operating system point release or a resumed run changed one of them.
CACHE_IDENTITY_FIELDS = (
    "model_repo",
    "model_revision",
    "weight_sha256",
    "device",
    "dtype",
    "chunk_size",
    "resolved_trunk_passes",
    "torch_version",
    "transformers_version",
)


def config_digest(config):
    """Return a short digest of the cache-keying fields of the backend configuration."""
    identity = {key: config[key] for key in CACHE_IDENTITY_FIELDS}
    canonical = json.dumps(identity, sort_keys=True, separators=(",", ":"))
    return sha256_text(canonical)[:16]


def record_cache_environment(cache_dir, config, digest):
    """Append this run's full environment to the cache's list, so mixing stays visible.

    The cache is keyed on the fields that change a structure. Everything else is recorded
    here instead of being discarded, so a later reader can see every distinct environment
    that contributed predictions to this cache rather than having to assume there was one.
    """
    path = os.path.join(cache_dir, "environments.json")
    entries = []
    if os.path.exists(path):
        with open(path) as handle:
            entries = json.load(handle)
    if not any(entry["config"] == config for entry in entries):
        entries.append({
            "config": config,
            "config_digest": digest,
            "first_seen_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        })
        write_atomic(path, lambda handle: json.dump(entries, handle, indent=2, sort_keys=True))
    return len(entries)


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
        args.model, revision=args.revision, dtype=getattr(torch, args.dtype)
    )
    model = model.to(args.device)
    model.eval()
    if args.threads is not None:
        torch.set_num_threads(args.threads)
    # chunk_size trades speed for peak memory in triangular attention. It does not change the
    # mathematics, but it can change floating-point summation order, so it is recorded.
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

    return model.output_to_pdb(outputs)[0], elapsed


def quarantine(path):
    """Move a cache file that failed validation aside, keeping it for inspection."""
    target = f"{path}.invalid-{time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())}"
    os.replace(path, target)
    return target


def visible(error, blind):
    """What a progress line may say about a failure.

    A validation message can quote the mean confidence it rejected, and a record identifier
    names its arm, so a failure printed in full would show part of the method ranking. In
    blind mode the line keeps the failure's type, which is what an operator needs, and the
    full message stays in the observation record.
    """
    return type(error).__name__ if blind else f"{type(error).__name__}: {error}"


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
    # bfloat16 is deliberately absent. The installed Transformers PDB serializer converts
    # tensors to NumPy directly and raises "Got unsupported ScalarType BFloat16", so a run
    # would fold correctly and then fail to write every structure.
    parser.add_argument("--dtype", default="float32", choices=["float32", "float16"])
    parser.add_argument("--chunk-size", type=int, default=None, dest="chunk_size")
    parser.add_argument(
        "--num-recycles",
        type=int,
        default=None,
        dest="num_recycles",
        help="omit to use config.max_recycles (4 trunk passes); an explicit N gives N+1 passes",
    )
    parser.add_argument(
        "--expect-manifest-sha256",
        default=None,
        dest="expect_manifest_sha256",
        help="refuse to run unless the manifest has this digest, to pin a frozen input set",
    )
    parser.add_argument("--limit", type=int, default=None, help="fold only the first N rows")
    parser.add_argument("--threads", type=int, default=None, help="torch intra-op threads")
    parser.add_argument(
        "--blind", action="store_true",
        help="keep confidence out of the progress log. The analysis plan asks that the "
             "allocation be chosen on deadline and throughput alone, and a record id names "
             "its arm, so printing confidence beside it would show the method ranking "
             "before that choice is frozen. Every value is still written to observations.csv.")
    args = parser.parse_args()

    if args.limit is not None and args.limit < 1:
        raise SystemExit(
            f"--limit {args.limit} is not a row count. A limit below one drops rows from "
            "the manifest while the run still completes under its frozen digest"
        )

    # One read, hashed and parsed as the same bytes -
    with open(args.manifest, "rb") as handle:
        manifest_bytes = handle.read()
    manifest_sha256 = hashlib.sha256(manifest_bytes).hexdigest()
    if args.expect_manifest_sha256 and manifest_sha256 != args.expect_manifest_sha256:
        raise SystemExit(
            f"manifest digest {manifest_sha256} does not match the expected "
            f"{args.expect_manifest_sha256}; the input set is not the frozen one"
        )

    rows = read_manifest(manifest_bytes.decode("utf-8"), args.manifest, args.limit)
    prepared = preflight(rows, args.manifest)
    passthrough = [c for c in rows[0] if c not in ("record_id", "sequence")]

    print(f"resolving {args.model}@{args.revision[:8]} weights", flush=True)
    weights = resolve_weights(args)
    print(f"loading on {args.device}/{args.dtype}", flush=True)
    model, tokenizer, versions, torch = load_model(args)

    resolved_passes = (
        model.trunk.config.max_recycles if args.num_recycles is None else args.num_recycles + 1
    )
    config = backend_config(args, versions, weights, resolved_passes, torch.get_num_threads())
    digest = config_digest(config)

    cache_dir = os.path.join(args.outdir, "cache", f"esmfold_v1_{digest}")
    os.makedirs(cache_dir, exist_ok=True)
    environments = record_cache_environment(cache_dir, config, digest)
    if environments > 1:
        print(
            f"note: {environments} distinct environments have written to this cache; "
            f"see {os.path.join(cache_dir, 'environments.json')}",
            flush=True,
        )

    # Each invocation gets its own run directory. Two runs sharing one directory is what let
    # a second invocation overwrite the provenance describing an existing observation table.
    stamp = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
    for attempt in range(100):
        run_id = f"{stamp}_{manifest_sha256[:8]}" + (f"_{attempt}" if attempt else "")
        run_dir = os.path.join(args.outdir, "runs", run_id)
        try:
            os.makedirs(run_dir, exist_ok=False)
            break
        except FileExistsError:
            continue
    else:
        raise SystemExit(f"cannot create a fresh run directory under {args.outdir}/runs")

    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
    write_atomic(
        os.path.join(run_dir, "provenance.json"),
        lambda handle: json.dump(
            {
                "config": config,
                "config_digest": digest,
                "cache_dir": os.path.relpath(cache_dir, repo_root),
                "run_id": run_id,
                "manifest": os.path.relpath(os.path.abspath(args.manifest), repo_root),
                "manifest_sha256": manifest_sha256,
                "requested_rows": len(rows),
                "limit": args.limit,
                "blind": bool(args.blind),
                "plddt_units": PLDDT_UNITS,
                "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            },
            handle,
            indent=2,
            sort_keys=True,
        ),
    )
    print(f"cache {cache_dir}\nrun   {run_dir}", flush=True)

    fieldnames = ["record_id"] + passthrough + OBSERVATION_FIELDS
    folded = {}
    observations = []
    for index, item in enumerate(prepared, start=1):
        row, clean, sequence_digest = item["row"], item["clean"], item["digest"]
        record = {key: row.get(key, "") for key in passthrough}
        record["record_id"] = row["record_id"]
        # Every field is initialized, so no later summary can raise KeyError on a record
        # that failed or was skipped before its measurements were taken.
        record.update({key: "" for key in OBSERVATION_FIELDS})
        record["raw_length"] = len(row["sequence"])
        record["clean_length"] = len(clean)
        record["removed_characters"] = "".join(item["removed"])
        record["clean_sha256"] = sequence_digest
        record["cache_quarantined"] = 0
        record["inference_seconds"] = 0.0

        if sequence_digest in folded:
            prior = folded[sequence_digest]
            record.update({k: prior[k] for k in OBSERVATION_FIELDS})
            record["source"] = "memory_reuse"
            # Inference time belongs to the one prediction that was computed. Copying it onto
            # every repeat would multiply the measured cost of the run by the multiplicity.
            record["inference_seconds"] = 0.0
            # No cache file was examined for a repeat, so a quarantine recorded against the
            # first occurrence must not be counted again here.
            record["cache_quarantined"] = 0
            observations.append(record)
            print(f"[{index}/{len(prepared)}] {record['record_id']} memory_reuse", flush=True)
            continue

        pdb_path = os.path.join(cache_dir, f"{sequence_digest}.pdb")
        try:
            source, elapsed = "inference", 0.0
            info = None
            if os.path.exists(pdb_path):
                try:
                    info = validate.inspect_file(pdb_path, clean)
                    source = "disk_reuse"
                except PdbError as error:
                    moved = quarantine(pdb_path)
                    record["cache_quarantined"] = 1
                    print(
                        f"[{index}/{len(prepared)}] {record['record_id']} cache file rejected "
                        f"({visible(error, args.blind)}); moved to "
                        f"{os.path.basename(moved)}, refolding",
                        flush=True,
                    )
            if info is None:
                pdb_text, elapsed = fold_one(
                    model, tokenizer, torch, clean, args.device, args.num_recycles
                )
                # Validate before publishing, so the cache never holds a file that would be
                # accepted on a later run without being re-checked.
                info = validate.inspect(pdb_text, clean, source=f"{record['record_id']} (fresh)")
                write_atomic(pdb_path, lambda handle: handle.write(pdb_text))
        except Exception as error:  # noqa: BLE001 - one failure must not stop the batch
            record["status"] = "failed"
            record["failure_reason"] = f"{type(error).__name__}: {error}"
            observations.append(record)
            print(f"[{index}/{len(prepared)}] {record['record_id']} FAILED "
                  f"{visible(error, args.blind)}", flush=True)
            continue

        record["status"] = "ok"
        record["source"] = source
        record["pdb_file"] = os.path.relpath(pdb_path, repo_root)
        record["pdb_sha256"] = sha256_file(pdb_path)
        record["inference_seconds"] = round(elapsed, 3)
        for key in (
            "n_residues", "n_atom_records", "n_ca_records",
            "mean_plddt_all_atom_points", "mean_plddt_ca_points",
            "min_plddt_ca_points", "max_plddt_ca_points",
        ):
            record[key] = info[key]
        folded[sequence_digest] = record
        observations.append(record)
        confidence = ("pLDDT(CA)=withheld" if args.blind
                      else f"pLDDT(CA)={info['mean_plddt_ca_points']:.2f}")
        print(
            f"[{index}/{len(prepared)}] {record['record_id']} L={len(clean)} "
            f"{confidence} {source} {elapsed:.1f}s",
            flush=True,
        )

    def write_observations(handle):
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(observations)

    write_atomic(os.path.join(run_dir, "observations.csv"), write_observations)

    computed = [r for r in observations if r["source"] == "inference"]
    disk = sum(1 for r in observations if r["source"] == "disk_reuse")
    memory = sum(1 for r in observations if r["source"] == "memory_reuse")
    failed = [r for r in observations if r["status"] == "failed"]
    unresolved = [r for r in observations if r["status"] != "ok"]
    quarantined = sum(r["cache_quarantined"] for r in observations)
    total_seconds = sum(r["inference_seconds"] for r in computed)

    print(
        f"\n{run_dir}\n"
        f"  requested {len(observations)}, newly folded {len(computed)}, "
        f"disk reuse {disk}, memory reuse {memory}, failed {len(failed)}\n"
        f"  {total_seconds:.1f}s of inference"
        + (f", {total_seconds / len(computed):.1f}s per new prediction" if computed else "")
        + (f"\n  {quarantined} cache files quarantined" if quarantined else ""),
        flush=True,
    )

    if unresolved:
        print(
            f"\n{len(unresolved)} of {len(observations)} requested observations are "
            f"unresolved; no completion marker written",
            flush=True,
        )
        for record in unresolved[:10]:
            reason = record["failure_reason"]
            if args.blind:
                reason = reason.split(":", 1)[0]
            print(f"  {record['record_id']}: {reason}", flush=True)
        return 1

    write_atomic(
        os.path.join(run_dir, "COMPLETE"),
        lambda handle: handle.write(
            json.dumps(
                {
                    "run_id": run_id,
                    "config_digest": digest,
                    "manifest_sha256": manifest_sha256,
                    "observations": len(observations),
                    "peak_rss_bytes": peak_rss_bytes(),
                    "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                },
                indent=2,
                sort_keys=True,
            )
        ),
    )
    print("  all requested observations resolved; COMPLETE written", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

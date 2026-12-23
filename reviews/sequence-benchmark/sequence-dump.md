# Recovering the generated sequences for the structural comparison

**PNASNEXUS-2026-01356 · 23 December 2026**

The structural comparison folds the same sequences the sequence comparison scored. Those
sequences were never written to disk. `evaluate.jl` stores pair counts, per-method scores and
fit metadata, so each fold's draws existed in memory and were discarded. The snapshot
archives in `reference-2026-12-22` hold the same three outputs and the comparison matrices
for the additional baselines, and no sequences either.

Generation is seeded, so the draws can be recovered by re-running rather than reconstructed
by inference. `evaluate_fold` draws from three fixed streams, `make_experiment_rng(42)` for
the chain starts, `12345` for the paired bootstrap indices and `713` for the empirical column
baseline, and it loads the published generation code out of `run_pfam_families.jl` by
SHA-256 so the sampler itself cannot drift.

## What was added

`write_sequences` in `evaluate.jl` writes one `.sequences` file per fit, holding the decoded
draw for every method: 900 rows per fold, which is 150 draws for each of the six methods. It
runs after every computation in `evaluate_fold`, consumes no random numbers, and writes only
when the `SEQUENCE_DUMP` environment variable is set, so an ordinary run produces exactly
what it always produced.

Each row records the fold, the method, the draw index, the kept alignment width and the
sequence, written with the 20 standard residues and a dash where the historical decoder left
a position without support. The structural pipeline strips those dashes under the same
cleaning rule the archived predictions used.

## Verification

The point of re-running is that the result can be checked rather than trusted. Every fit
output was compared against the archived snapshot:

| Check | Result |
|---|---:|
| Archived fit files compared | 2,025 |
| Byte-identical | 2,025 |
| Differing | 0 |
| Missing | 0 |

That covers the `.counts`, `.scores` and `.fit` file of all 675 fits, which is 135 families
across five folds. Because the scores reproduce exactly, the draws that produced them are the
same draws, so the 607,500 recovered sequences are the ones the benchmark scored rather than
a fresh sample from the same procedure.

The run also confirms that the benchmark reproduces under the pinned environment recorded in
[Manifest.toml](../../code/Manifest.toml), at Julia 1.13.5.

## Reproduce

Regeneration takes about 45 seconds on twelve threads, so the dump is not committed. Storing
607,500 sequences would add bulk to the repository for something a single command recreates
byte for byte.

```sh
python3 code/analysis/sequence_benchmark/prepare.py <run>/inputs
SEQUENCE_DUMP=1 JULIA_NUM_THREADS=12 \
    julia --project=code code/analysis/sequence_benchmark/evaluate.jl <run>
```

To repeat the verification, extract `filtered/fits/*` from every archive in
`reference-2026-12-22` and compare it against `<run>/fits`.

## What this does not settle

The structural comparison folds a subset, not all 607,500 draws. The
[workload table](structure-inventory/review/workload.csv) allocates 30 draws per method per
fold rather than 150, alongside the held-out natural sequences and the family's experimental
reference. Choosing that subset reproducibly, attaching the references and freezing the
result with checksums is the next step, and it is what the input manifest will record.

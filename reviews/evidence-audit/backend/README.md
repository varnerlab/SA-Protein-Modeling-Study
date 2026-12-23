# Does the local ESMFold backend reproduce the retired API?

**PNASNEXUS-2026-01356 · Backend equivalence test · 23 December 2026**

**The backend is a usable replacement. Treat predictions below a mean confidence of 70 as backend-sensitive and report them as such.** The ESM Atlas folding API used in the submitted manuscript has been retired and returns HTTP 410. We replaced it with ESMFold v1 through Transformers, pinned to checkpoint revision `75a3841e`, and compared 160 new predictions against their archived counterparts.

Confidence and score agreement are close. Structural agreement is close except where the predictor reports that it does not know the answer.

## What the comparison found

Each new prediction was paired with the archived prediction for the same input. The two predicted structures were superposed on each other directly, because two different structures can score alike against a shared reference. Both were also rescored against the same reference file under the historical whole-chain normalization. Confidence values are in points on the 0 to 100 scale.

| Criterion | Result | Preregistered limit |
|---|---:|---:|
| Median absolute confidence difference | 0.014 | 0.5 |
| 95th percentile absolute confidence difference | 0.246 | 2.0 |
| Median absolute reference score difference | 0.00002 | 0.002 |
| 95th percentile absolute reference score difference | 0.00094 | 0.01 |
| Malformed or missing predictions | 0 | 0 |
| Atom count mismatches | 0 | 0 |
| Old-against-new structure score at or above 0.99 | see below | 95% of cases |

Replaying the archived reference scores from the archived coordinates reproduced the archived table with a maximum deviation of zero, so a difference in this comparison reflects the backend rather than an error in the replay.

## The one criterion that does not pass outright

The structural agreement criterion falls either side of its limit depending on a choice that was never specified.

| Unit of analysis | At or above 0.99 | Against the 95% limit |
|---|---:|---|
| Per requested observation | 150 of 160, 93.75% | below |
| Per distinct input sequence | 140 of 147, 95.24% | above |

**We report both and treat the criterion as not met.** The per-sequence figure is the more informative one, because folding is deterministic for a given input and configuration. Two independent loads of the checkpoint produced byte-identical coordinates, so a repeated sequence contributes no additional evidence about backend agreement. That argument was made after seeing the result, which is why we do not claim the criterion passed.

The ten observations below the limit are seven distinct sequences. Three appear twice because the bootstrap condition resamples the stored sequences.

## Where the disagreement sits

Disagreement concentrates in the predictions the model itself reports as unreliable.

| Group | Observations | Median archived confidence | Below confidence 70 |
|---|---:|---:|---:|
| Below structure score 0.99 | 10 | 68.4 | 5 of 10 |
| At or above 0.99 | 150 | 83.8 | 27 of 150 |

The two weakest cases are a 23-residue zinc finger at archived confidence 52.28 and a 79-residue PDZ domain at 46.43, which disagree structurally at 0.781 and 0.956. In both the backends agree closely on the confidence itself, differing by 0.24 and 0.50 points. The backends therefore agree about how uncertain the prediction is and place the uncertain geometry differently. Seven of the ten were selected because they were the least confident prediction in their cell or the closest to a reporting threshold, so this sample oversamples exactly the cases where disagreement is expected.

This bears on how the revised analysis should report structures below the confidence threshold of 70. Those predictions were already weak evidence about a fold. They are also the predictions least likely to be stable across backends.

## What this test cannot establish

The sample covers five observations per family and condition, with the confidence extremes and threshold cases deliberately oversampled. It cannot support inference about the population, and it cannot establish that the family-level conclusions in the submitted manuscript are preserved. That requires reassessing those claims on a consistent backend, not an engineering comparison. The preregistered limits are engineering acceptance thresholds chosen before the comparison. They are not established equivalence standards for this model.

## Measured cost

The 147 distinct predictions took 1,838 seconds in total, with no failures. Fitting elapsed time against input length gives

```
seconds = 4.05 + 1.09 (L/100) + 3.43 (L/100)^3
```

with a median absolute residual of 0.33 seconds across lengths 22 to 262. Applying that fit to the per-fold call counts and length ranges in the [workload table](../../sequence-benchmark/structure-inventory/review/workload.csv) brackets the 46-family main comparison at 87 to 142 hours for one observation per chain and 159 to 259 hours for two. The brackets evaluate the fit at the shortest and longest input in each fold, so the true cost falls between them. These results support the [existing estimates](../../sequence-benchmark/structure-inventory/review/budget.csv) of 122 to 135 and 223 to 246 hours rather than replacing them. The longest input in the allocation is 507 residues and the longest measured here is 262, so the upper bracket extrapolates.

## Reproduce

The [provenance record](provenance.json) gives the checkpoint revision, weight digest, device, precision, thread count and the resolved trunk-pass count. An unspecified recycle argument uses `config.max_recycles`, which is four trunk passes, while an explicit argument of four gives five, so the resolved count is recorded rather than the requested one. The archived API wrote confidence values on the 0 to 1 scale and this implementation does the same, so the historical rescaling rule applies unchanged.

```sh
cd code/structure-validation/esmfold-backend
.venv/bin/python make_manifest.py --mode gateb --per-cell 5 --out gateb_inputs.csv
.venv/bin/python fold.py --manifest gateb_inputs.csv --outdir predictions --device cpu --dtype float32
.venv/bin/python compare_gateb.py --run predictions/esmfold_v1_0c4db38c0c9d3032
```

The archived predictions are never written to. Each run writes to a directory named by a digest of its backend configuration. [Inputs](gateb_inputs.csv) · [Per-prediction records](observations.csv) · [Paired comparison](gateb_comparison.csv)

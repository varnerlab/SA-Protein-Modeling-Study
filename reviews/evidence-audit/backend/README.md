# Does the local ESMFold backend reproduce the retired API?

**PNASNEXUS-2026-01356 · Backend equivalence test · 23 December 2026**

**The backend is a usable replacement. Treat predictions below a mean confidence of 70 as backend-sensitive and report them as such.** The ESM Atlas folding API used in the submitted manuscript has been retired and returns HTTP 410. We replaced it with ESMFold v1 through Transformers, pinned to checkpoint revision `75a3841e`, and compared 160 new predictions against their archived counterparts.

Confidence and score agreement are close. Structural agreement is close except where the predictor reports that it does not know the answer.

## What the comparison found

Each new prediction was paired with the archived prediction for the same input. The two predicted structures were superposed on each other directly, because two different structures can score alike against a shared reference. Both were also rescored against the same reference file under the historical whole-chain normalization. Confidence values are in points on the 0 to 100 scale throughout.

| Criterion | Result | Preregistered limit |
|---|---:|---:|
| Median absolute confidence difference | 0.014 | 0.5 |
| 95th percentile absolute confidence difference | 0.253 | 2.0 |
| Median absolute reference score difference | 0.00002 | 0.002 |
| 95th percentile absolute reference score difference | 0.00094 | 0.01 |
| Maximum archived score replay deviation | 0 | 1e-5 |
| Maximum archived confidence replay deviation | 1.4e-14 | 1e-6 |
| Atom count mismatches | 0 | 0 |
| Old-against-new structure score at or above 0.99 | see below | 95% of cases |

The two replay criteria recompute each archived value from the archived coordinates and compare it against the stored table. Both reproduce it, so a difference elsewhere in this comparison reflects the backend rather than an error in the replay.

Acceptance is computed only after reconciliation. All 160 requested observations produced a complete set of comparisons, and the comparison refuses to compute any statistic if even one is missing. The [controls protocol](../controls/protocol.md) already required complete, sequence-verified predictions with no unresolved errors, and linear quantile interpolation. An earlier version of this script met neither. It dropped a failed comparison from the statistics while still reporting zero missing comparisons, and it rounded quantiles to the nearest ordered observation. Codex showed that three simulated alignment failures among the disagreeing observations were enough to move the reported result from fail to pass. As a regression test, removing the cache file behind the two worst-agreeing observations now halts the comparison with `GATE B NOT EVALUATED` and computes no statistics at all.

## The one criterion that does not pass outright

The structural agreement criterion falls either side of its limit depending on the unit of analysis.

| Unit of analysis | At or above 0.99 | Against the 95% limit |
|---|---:|---|
| Per requested observation | 150 of 160, 93.75% | below |
| Per distinct input sequence | 140 of 147, 95.24% | above |

**We report both and treat the criterion as not met.** The per-sequence figure is the more informative one, because folding is deterministic for a given input and configuration. Two independent loads of the checkpoint produced byte-identical coordinates, so a repeated sequence contributes no additional evidence about backend agreement.

Reporting both denominators is this project's existing practice rather than a second look after an unwelcome result. The earlier fixed-panel audit recorded the same two units in [its summary](../controls/backend_summary.csv), as `planned_rows` and `unique_sensitivity`, and its second unit is the distinct-sequence denominator: its panel holds 128 observations and 113 distinct sequence digests, which are exactly the two planned counts in that file. Its selection rule in the [controls protocol](../controls/protocol.md) also took distinct input hashes within each cell, where the panel here takes observations, which is why this panel holds 160 observations against 147 sequences.

That earlier audit reached the same conclusion. It failed its own direct structural criterion, and its weakest observation is the same 23-residue zinc finger measured here, at 0.78098 against 0.78100. The disagreement is therefore a reproduced property of local ESMFold against the retired API, not an artifact of this panel or this code.

The ten observations below the limit are seven distinct sequences. Three appear twice because the bootstrap condition resamples the stored sequences.

## Where the disagreement sits

Disagreement concentrates in the predictions the model itself reports as unreliable.

| Group | Observations | Median archived confidence | Below confidence 70 |
|---|---:|---:|---:|
| Below structure score 0.99 | 10 | 68.4 | 5 of 10 |
| At or above 0.99 | 150 | 83.8 | 27 of 150 |

The two weakest cases are a 23-residue zinc finger at archived confidence 52.28 and a 79-residue PDZ domain at 46.43, which disagree structurally at 0.781 and 0.956. In both the backends agree closely on the confidence itself, differing by 0.25 and 0.51 points. The backends therefore agree about how uncertain the prediction is and place the uncertain geometry differently. Nine of the ten were selected because they were the least confident prediction in their cell or the closest to a reporting threshold, so this sample oversamples exactly the cases where disagreement is expected.

One observation crosses a reporting threshold. The bootstrap prediction at index 24 in the RRM family moves from 70.041 to 69.972 points of all-atom confidence, crossing the threshold of 70. Its alpha-carbon confidence stays above the threshold, at 75.923 and 75.846, and no observation crosses the reference score threshold of 0.5. Crossings are now counted separately for each convention and printed by the comparison, rather than being found by inspection afterward.

This bears on how the revised analysis should report structures below the confidence threshold of 70. Those predictions were already weak evidence about a fold. They are also the predictions least likely to be stable across backends.

## What this test cannot establish

The sample covers five observations per family and condition, with the confidence extremes and threshold cases deliberately oversampled. It cannot support inference about the population, and it cannot establish that the family-level conclusions in the submitted manuscript are preserved.

It is also not the manuscript's scoring protocol. This comparison uses all-atom confidence and the historical whole-chain reference, because its purpose is to reproduce the submitted numbers. The established protocol in `score.py` and `summarize.py` measures confidence over alpha carbons and scores against reviewed observed domains. On this panel the reference convention alone moves 60 of 160 classifications across the 0.5 threshold, from 94 observations above it under whole-chain normalization to 154 under reviewed domains, and it moves the archived and local predictions identically. Revised manuscript measurements must come from the domain protocol, not from this script.

The preregistered limits are engineering acceptance thresholds chosen before the comparison. They are not established equivalence standards for this model.

## How the inputs and outputs are checked

The archived table records a digest of each predicted sequence but not the sequence, so each input is reconstructed from its archived PDB file. That reconstruction is verified rather than trusted. Every archived file must parse under one strict rule set, the digest of every reconstructed sequence must equal the digest the archive recorded, and the recomputed confidence must equal the recorded value. The whole inventory is checked before any selection happens, because selecting from a silently reduced inventory still yields a manifest of the requested size.

| Check | Result |
|---|---:|
| Archived predictions parsed | 2,352 of 2,352 |
| Reconstructed sequence digests reproduced | 1,576 of 1,576 |
| Archived confidence reproduced, in points | within 1.4e-14 |
| Inventory counts matched | 1,576 observations, 1,272 sequences, 32 cells |
| Deliberate corruptions rejected | 18 of 18 |
| Self-test scenarios behaving correctly | 16 of 16 |

The corruption cases include a file holding a single alpha carbon, a structure truncated to half its residues, a dropped interior residue, a second chain, an alternate location, an insertion code, a non-standard residue, a numbering gap, a non-finite coordinate, and a well-formed prediction of a different protein. Each is rejected for its own stated reason. The self-test also confirms that a truncated, empty or wrong-protein cache file is quarantined and refolded, and that the refold is byte-identical to the original.

Every prediction is validated against the sequence that was requested before it is recorded, whether it was folded in this run or read from the cache, and a file is published to the cache only after it validates. A run that leaves any requested observation unresolved writes no completion marker, and the comparison refuses a run with no marker.

## Measured cost

The 147 distinct predictions took 1,770 seconds in total, with no failures. Fitting elapsed time against input length gives

```
seconds = 3.52 + 2.30 (L/100) + 3.06 (L/100)^3
```

with a median absolute residual of 0.22 seconds across lengths 22 to 262. Applying that fit to the per-fold call counts and length ranges in the [workload table](../../sequence-benchmark/structure-inventory/review/workload.csv) brackets the 46-family main comparison at 84 to 134 hours for one observation per chain and 154 to 246 hours for two, with the 12 sensitivity families adding 17 to 21 and 31 to 39 hours. The brackets evaluate the fit at the shortest and longest input in each fold, so the true cost falls between them. These results support the [existing estimates](../../sequence-benchmark/structure-inventory/review/budget.csv) of 122 and 223 hours rather than replacing them. The longest input in the allocation is 507 residues and the longest measured here is 262, so the upper bracket extrapolates.

## Reproduce

The [provenance record](provenance.json) gives the checkpoint revision, weight digest, device, precision, thread count and the resolved trunk-pass count. An unspecified recycle argument uses `config.max_recycles`, which is four trunk passes, while an explicit argument of four gives five, so the resolved count is recorded rather than the requested one.

The prediction cache is keyed on the nine fields that can change a structure, including the weight digest, so a re-downloaded checkpoint cannot reuse predictions made with different weights. The thread count and the platform are recorded but do not key the cache: folding one sequence under two and eight threads produced byte-identical files, and that digest also matches the one produced before this backend was rewritten. Every distinct environment that writes to a cache is listed in its `environments.json`, and a run announces when more than one has contributed.

```sh
cd code/structure-validation/esmfold-backend
.venv/bin/python selftest.py --outdir /tmp/esmfold-selftest
.venv/bin/python make_manifest.py --mode gateb --per-cell 5 --out gateb_inputs.csv
.venv/bin/python fold.py --manifest gateb_inputs.csv --outdir predictions \
    --expect-manifest-sha256 f2d3560a51e222d013e53c79d87ca2ccff3f024ceff572f8337e50045c257ba9
.venv/bin/python compare_gateb.py --run predictions/runs/<run_id>
.venv/bin/python fit_cost.py --run predictions/runs/<run_id>
```

The archived predictions are never written to. [Inputs](gateb_inputs.csv) · [Per-prediction records](observations.csv) · [Paired comparison](gateb_comparison.csv) · [Cost fit](cost_fit.json)

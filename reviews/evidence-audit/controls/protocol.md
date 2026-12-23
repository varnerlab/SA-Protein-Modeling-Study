# Checking the archived controls and local predictor

**Internal protocol · 22 December 2026 · Fixed before local prediction**

## Natural controls

Reconstruct the alignment filters in the original row order. Verify the cleaned alignment against the archived file and each folded input against the prediction inventory. An intact domain contains all residues in the original ungapped seed interval. The comparison unit is the seed row. Preserve duplicate rows and flag ambiguous residues. Use the archived stored subset for both predictors. Describe intact and shortened rows separately and count exact length matches to stochastic attention (SA) generation. Follow the [domain scoring rules](../structure/protocol.md) for both TM-score normalizations and coverage fractions. Subgroup differences can reflect which proteins survived filtering intact. A paired estimate of the effect of deleting residues requires two predictions for the same source row.

## Local ESMFold check (Gate B)

Use the 1,576 archived ESMFold observations. Within each family and condition, take four distinct input hashes in order of lowest Cα confidence, highest Cα confidence, closest to 70 confidence points and closest to 0.5 reference-domain TM-score. Resolve ties by lower archive index. Add the longest input in each family if no selected row spans its maximum length. Run one low-confidence observation per family first, starting with the shortest, then interleave the remaining conditions across families. Repeat the first input separately to check repeatability. Keep the repeat out of the denominator.

Use the pinned public ESMFold v1 weights on CPU with 32-bit floating point, one input at a time and the checkpoint's default recycling. Compare mean Cα confidence in points from the serialized coordinates, which matches the precision available for historical predictions. Retain the unrounded local value. Compare both predictions to the same observed reference domains. Also align each new prediction directly to its archived counterpart with TM-align, normalizing by the archived length. Record every change in the strict thresholds above 70 and 0.5.

Apply the [proposed engineering tolerances](../../codex-rebuild-plan-review.md). Median and 95th percentile absolute differences must be at most 0.5 and 2 confidence points, and 0.002 and 0.01 reference TM-score units, respectively. Use linear quantile interpolation. At least 95% of direct alignments must score 0.99 or higher. Require complete, sequence-verified predictions with no unresolved errors. Stop early for a definitive failure if even perfect remaining predictions could no longer meet a tolerance. A partial run without such a failure is inconclusive.

These limits screen for gross implementation differences. They cannot certify small effects within families. Keep comparisons between methods on one implementation throughout. Defer any expansion beyond the archive until the sampling plan, independent controls and compute budget are agreed.

## Follow-up checks within the eight archived families

**Added after the subgroup audit and before predicting any missing controls.** Hold the existing SA and unchanged natural scores fixed. Calculate the mean score the missing intact rows would need to erase the observed difference. Bound each missing score by the maximum possible fraction of the normalization length that can align. Allow for rounding in the archived TM-align output. This is a sensitivity calculation conditional on the archive. It gives no probability that the missing controls achieve those scores.

For a small test of the full comparison, take the first shortened stored row in archive order per family. Predict that filtered input and its original ungapped domain on the same local model. Separately take the first SA row in archive order with a consensus-with-noise match in the [two-point analysis](../consensus/pairs.csv). Predict both members locally. Keep WW as a test of the procedure despite limited matching. Use all eight families and all four inputs per family, with no replacement on failure. Log the input hashes and both coverage fractions. These 32 predictions check the procedure and cost. One pair per comparison per family cannot establish a family effect or rank the methods.

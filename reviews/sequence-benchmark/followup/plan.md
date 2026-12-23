# Analysis decisions after the gap audit

**22 December 2026 · Follow-up to the [intact refit](../intact/README.md)**

The [reference archive](../reference-2026-12-22/archives.csv) freezes the earlier results. We inspected the paired resampling controls and the gap counts before specifying these follow-ups. This is an exploratory revision analysis. The original prespecified comparison remains labeled as a retained-column study.

## Which benchmark answers which question?

Use the [intact cohort](../intact/plan.md) for the new comparisons. Fix the same 120 primary and 15 supplementary families, five grouped splits, relabeled inputs, numerical settings and decoder. The paired reconstruction control shows that the representation alone can fill almost every gap. Keep the discrepancy visible. Do not trim outputs, tune a threshold on these families or substitute a new method under the original name. Limit conclusions to statistical agreement with natural alignments.

For each pair, divide agreements by positions occupied on either side. A double gap earns no credit. Count test-only residues in that denominator. Report the existing shared-position analysis separately with its losses of coverage. Diversity error and both directions of nearest identity quantify different properties. Also show the fraction of held-out groups with any member reaching 50% identity to an output, and the error in per-column label frequencies. Report total variation on jointly observed columns, weighted by the number of such columns in each split. To include missingness, separately compute the root mean squared difference in occupancy frequencies across all original columns and splits, including test-only columns.

## Secondary comparisons

Within each split, match on nearest training identity using the original maximum-cardinality, minimum-distance rule. Allow two percentage points, then one point for the consensus sensitivity. Require 75 pairs per split and at least ten within-split test pairs over at least three qualifying splits per family. Keep all denominators and report zero eligible families. Compare SA with consensus, the tree, both profiles and Potts. Contrast final Potts observations with their actual starts, preserving repeats. Report results for the primary panel, both depth bands, length bands for starts and a separate supplement. Use the original 10,000 stratified family bootstrap draws for primary comparisons. Treat tiny matched subsets as descriptive.

## Covariation

Use the natural test reference and the same complete-pair estimator, 80% column rule, pseudocounts and average product correction as the [natural check](../intact/audit.md). Compare correlations with the held-out reference for SA and the empirical profile hidden Markov model. For SA, repeat the fit on nine independent permutations of the observed training labels within each column, preserving every gap and all column counts. Hold the test set and method random stream fixed. Verify the unshuffled comparisons against the archived integer counts. Average the five fold correlations per family, then compare the observed family average with the median of the nine shuffled averages. Use these controls descriptively. Nine permutations cannot support precise tail probabilities. Report raw and corrected correlations. Keep the natural test shuffles separate. Do not infer physical contacts, causal coupling or function.

## Timing

Apply the [timing selection rule](../potts/plan.md) to the new training widths. For fold one, select the tenth of twenty families ordered by width and accession in each of the six cells. Use a dedicated serial run with a warm-up and three measured repetitions for SA and Potts. Verify agreement with saved counts outside the timed region. Report paired median ratios only for these implementations and cases. No structure prediction enters this analysis.

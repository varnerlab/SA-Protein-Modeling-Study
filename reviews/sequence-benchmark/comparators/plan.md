# Additional controls for the held-out comparison

**22 December 2026 · Follow-up specified after the SA and consensus results, before scoring the added controls**

## What this comparison can establish

The [first analysis](../README.md) found higher nearest held-out identity for stochastic attention (SA) than for consensus with noise, alongside greater error in the distribution of pairwise identities. Test whether the contrast extends to models that account for gap patterns or dependence between columns. Keep the 120 primary families, 15 annotation supplements, five test partitions, retained training rows and column masks fixed. Include all planned comparisons and report failures. Do not change the earlier results.

Reuse the [site-specific category labels](../protocol.md). A category at one position need not denote the same residue at another. Fit only on the training partition. Use 150 observations per fit with seed 42 for the added controls. Record summary statistics and input checksums. Preserve missing observations and never fill a missing site with a common residue.

## Additional comparisons

1. **Categorical profile hidden Markov model (HMM).** Use the installed HMMER implementation. Fix one match state per retained column. Use position-based row weights, the actual training count and empirical parameters. This avoids associating chemical properties with the arbitrary category names. Use the emission alignment to track the original match positions. Count insertion columns separately and score deletions as missing. Record retained lengths, coverage and failure counts. As a sensitivity check, repeat with a symmetric add-one prior. This second setting can have substantial influence on small training sets.
2. **Dependence tree.** Fit a categorical Chow–Liu tree using empirical mutual information between columns, treating missingness as a separate category. Use a maximum-weight spanning tree with deterministic ties. Sample from empirical conditional frequency tables. The tree permits one parent per column. It tests whether reproducing selected pairwise associations changes the proximity and diversity comparison. It cannot represent arbitrary networks of couplings.

These are statistical controls for relabeled columns. They do not reproduce the original amino-acid-specific HMM, a Potts model or a pretrained language model. Keep the independent-column and resampling controls in view.

## Endpoints

Apply the original 80% overlap rule, preserving duplicates. Recompute the paired results from the same valid splits for each method and SA. Include a family in the diversity comparison if all five fits completed and at least ten usable test pairs span at least three comparable splits. Compare the distributions of within-split identities pooled across those splits. Report mean absolute differences over percentiles 1 through 99. Separately report total variation from held-out site frequencies, group coverage at 50% identity, identity to training rows, output-to-test identity and the reverse search over jointly comparable test domains. Report the number of eligible comparisons and the amount of missing data.

Match outputs within each split on identity to the nearest training example using the existing two-point limit. Require at least 75 matches per included split and the same family eligibility rules. If overlap is sparse, restrict interpretation to the matched subset. Do not lower the threshold. Summarize paired family differences with 10,000 bootstrap resamples within the original sampling cells. Report the two depth bands separately and keep supplementary families outside the primary result. All signed differences in this follow-up are SA minus the named control.

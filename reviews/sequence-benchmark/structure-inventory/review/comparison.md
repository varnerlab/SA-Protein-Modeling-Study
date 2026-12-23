# Proposed structural comparison

**22 December 2026 · Analysis plan before new prediction scores**

The primary question is whether predicted structures for stochastic attention (SA) outputs resemble the experimental reference domain more closely than predictions for consensus with noise. Complete held-out natural domains provide a second comparison. A score measures agreement with a deposited structure under one predictor. It cannot establish experimental folding, function or absence of predictor bias.

## Cohort and comparisons

Keep the [120-family sequence benchmark](../../README.md) intact and use the [reference decisions](decisions.csv) for structure only. Record the final roster, model and input checksums before scoring. Do not substitute families after seeing scores. Keep the eight historical families separate. Retain the submitted alignment filter, decoder and historical rounding convention. Use complete eligible natural domains for evaluation and keep the original five group partitions.

Use one local ESMFold implementation for all three groups. The [implementation check](../../../evidence-audit/controls/README.md) failed its agreement criterion. Pooling archived predictions with new ones could therefore confound the comparison. This plan budgets one predictor. The original AlphaFold2 results describe the historical cases only.

The proposed main analysis covers all five splits per family. The full allocation includes observations one and four from each of the 30 SA chains per split, the first 60 consensus observations and every eligible intact held-out domain. The reduced allocation includes the first observation per chain and the first 30 consensus observations per split. Preserve the original multiplicity when reusing a prediction for identical inputs. Count every natural domain once across splits.

Report sensitivity families separately by reason. Exclude the natural control from the same source accession as the reference in each affected family. In families containing nonstandard seed rows, exclude those entire rows from training and testing and document any change to the fitted alignment width. Use model 1 for each selected reference. The [review](README.md) identifies the NMR case without a deposited representative.

The [archived anonymous counts](../../reference-2026-12-22/README.md) support a workload estimate. They cannot be folded. The structural study needs a separate, checked input record. Document any differences from the anonymous benchmark, including training-row eligibility, before interpreting the comparison.

## Estimation and reporting

- Use the template modeling score (TM-score) normalized by observed reference-domain length as the primary measure. Also report normalization by predicted length, both coverage fractions, aligned length, root-mean-square deviation and mean alpha-carbon confidence. Use verified domain intervals. Average repeated intervals within a prediction and retain all interval scores. Never select the largest score.
- Compare group means within a split. Average the five differences within each family, then take the median across families. Report the SA minus consensus contrast first. Report SA minus natural and consensus minus natural as context. The natural group size varies by split, so include a check weighting split differences by natural group size.
- Show each family's distributions, medians, quartiles, extremes, denominators and fractions above TM-score 0.5 and confidence 70. Treat thresholds as descriptive, especially on short domains. Show length, alignment depth, gap fraction and reference availability alongside the results.
- Report a 95% percentile interval from 10,000 resamples of experimental entries, carrying both families from 8A3D together. Also report the estimate with that entry removed. Within-family checks keep repeated observations from each chain together and group chains by starting row in a sensitivity analysis. Overlapping training folds do not provide independent replicates. Report family differences descriptively.
- Use all eligible complete natural controls for the main contrast. Report exact length matches separately with their own coverage. Show distributions of identity to the nearest training example. Within each split, match SA and consensus observations without replacement at a maximum difference of two percentage points in this identity. Maximize the number of matches, then minimize the total difference. Report unmatched counts and omitted families. Neither length nor identity matching ensures equivalent experimental context.
- Keep failed and missing predictions in the inventory with their reasons. Allow one repeat for a documented technical failure under the same configuration. Preserve the failure count even if the repeat succeeds. Report the complete five-split comparison separately from any available-case summary. Do not replace failed observations or score them as zero.

## Pilot decision

The pilot would use split 1 and the reduced allocation in four families. PF01394 tests repeated intervals, PF01776 tests a chain from a shared entry, PF04280 covers the gap in the timing data, and PF07814 includes the longest held-out input. PF03474 tests the missing-reference path. Its expected result is a recorded absence and no reference score. Selection used metadata and lengths only.

Check input identity, repeated-chain accounting, residue coverage, memory, elapsed time and both score normalizations before scaling. Recompute the budget from the actual distinct inputs. Decide whether the full or reduced allocation fits the confirmed deadline without seeing the pilot's method rankings. Include pilot predictions in the chosen allocation only when all settings and inputs match. If neither allocation fits, report the achieved coverage and keep conclusions limited to the observed data.

## Addendum, 23 December 2026: the pilot roster

Recorded before any prediction was run, so the expansion cannot be read as a response to
scores.

The pilot folds six families on split 1 under the reduced allocation, not the four this plan
first named. PF07978 and PF01780 were added because the original four exercise none of two
accounting paths the main run depends on. All four pilot fits draw 30 distinct starting rows,
so repeated starts go untested; PF07978 split 1 draws 13 distinct starts. The pilot also held
only one member of the pair sharing entry 8A3D, so the aggregation that keeps both families
together in the bootstrap went untested; PF01780 is the second member.

| Family | Attention | Consensus | Natural | Total | Path exercised |
|---|---:|---:|---:|---:|---|
| PF01394 | 30 | 30 | 9 | 69 | five repeated intervals |
| PF01776 | 30 | 30 | 18 | 78 | shared entry 8A3D |
| PF01780 | 30 | 30 | 20 | 80 | shared entry 8A3D |
| PF04280 | 30 | 30 | 13 | 73 | label chain recorded as NA |
| PF07814 | 30 | 30 | 12 | 72 | longest input, 507 residues |
| PF07978 | 30 | 30 | 6 | 66 | 13 distinct starting rows |
| **Total** | **180** | **180** | **78** | **438** | |

All 438 sequences are distinct and run from 35 to 507 residues. PF03474 stays outside the
count as the expected missing-reference case. The [workload table](workload.csv) and
[budget](budget.csv) still describe the four-family pilot of 292 observations, and are left
as the record of what was planned before this addendum.

The choice between the full and reduced allocation still rests on the confirmed deadline and
measured throughput alone. The folding backend is run with `--blind` so that neither the
progress log nor a failure message carries a confidence value next to a record identifier,
since a record identifier names its arm.

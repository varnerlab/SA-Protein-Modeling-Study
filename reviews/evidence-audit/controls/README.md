# What the controls change for the revision

**PNASNEXUS-2026-01356 · Internal decision memo · 22 December 2026**

**Keep the corrected structural figures. Limit the claim to agreement with the observed reference domains for the inputs tested.** The archived results give us no comparison against unseen natural proteins. A small local test shows that we can compare stochastic attention (SA) and consensus with noise on the same predictor. It cannot tell us which method typically scores higher.

## What survives the natural control check?

Of the 376 stored inputs folded by both predictors, 214 retained all residues in the original domain. Among those intact training controls, SA had a higher mean reference-domain TM-score in six of seven assessable families with each predictor. The exceptions were SH3 for ESMFold and zf-C2H2 for AlphaFold2. All 37 Pkinase controls lost residues.

The [subgroup figure](subgroups.png) shows how restricting to intact, equal-length rows reduces RRM’s ESMFold difference from +0.0744 to +0.0009. That restriction changes which proteins are compared. A [separate calculation](natural.md) keeps all rows and bounds the effect of replacing shortened controls with intact predictions. In WW and Defensin_beta, even the highest possible replacement scores leave a positive mean difference under both predictors and both normalizations.

The [32-prediction pilot](pilot.md) used one matched SA and consensus pair and one shortened and intact training pair per family. Restoring the deleted residues moved individual scores in both directions. The matched examples also varied by family. All local comparisons used one implementation. No AlphaFold2 predictions were added.

## Can we combine archived SA predictions with fresh controls?

**Use one predictor implementation for all arms of a new comparison.** The [engineering check](protocol.md) required direct TM-scores of at least 0.99 for at least 95% of 128 archived and local ESMFold pairs. The seventh miss occurred at position 82 in the [fixed order](backend_panel.csv). The best possible final result was then 121 of 128, or 94.53%. The ordered test stopped there. Five [Pkinase cases](backend_prefetch.csv) later in the list had already started in parallel. All five met the direct agreement threshold. They are archived separately and cannot change the decision.

The seven misses represented five distinct inputs. Two cases occurred in both the stored and bootstrap groups. An [analysis counting each input once](backend_summary.csv) remains inconclusive, with 74 of 113 distinct inputs checked at the stopping point. The panel deliberately sampled difficult cases. Its miss rate cannot estimate a population error rate.

**Two predictions can agree with the reference to the same degree and still differ from one another.** In the [82 ordered comparisons](backend_pairs.csv), the largest absolute change in reference TM-score was 0.00388. The largest change in mean confidence at the alpha carbon was 0.68 points. No case crossed the 0.5 similarity or 70 confidence thresholds. One zf-C2H2 input scored 0.29964 and 0.29928 against the reference, yet the two predictions scored only 0.78098 against each other. This check cannot determine whether either implementation systematically favors SA.

## Next decision

**Pause larger folding runs until the broader sequence test is defined.** The [split check](holdout.md) shows how to reserve natural controls before fitting. Keep these eight families as retrospective examples. For a fresh benchmark, include naturally small families and report failures, missing references and measured lengths. Reviewer 1 asked for more than 100 families. The present pilot does not address that breadth.

If retaining a comparison of predicted structure across methods, sample across all 30 SA chains and report the distribution of distances from the training set. Include a separate matched analysis where overlap permits. The [generation settings](filtering.csv) confirm that the archived code rounded the larger of five and twice the critical inverse temperature to the nearest integer. A ceiling would change zf-C2H2 from 9 to 10, and PDZ, Pkinase and Defensin_beta from 6 to 7. Correct the description of the historical run and freeze the rule before a fresh fit.

| Alternative calculation on the existing families | Distinct predictions | Estimated serial hours |
|---|---:|---:|
| Shortened and intact versions of the 162 affected rows only | 324 | 2.1 |
| First 50 SA and 50 consensus outputs per family plus both natural sets | 1,338 | 5.6 |
| Two SA outputs per chain and 60 consensus outputs per family plus both natural sets | 1,498 | 6.3 |
| All 816 pairs from the diversity comparison, without natural controls | 1,632 | 8.5 |

These [cost estimates](budget.csv) use observed family-specific median CPU times. The scenarios overlap and should not be added. The two natural sets are the stored rows and the original intact domains for the same rows. Reusing identical inputs saves 214 predictions in either four-group scenario. The 60-output scenario takes draws one and four of each chain and the first 60 consensus draws. No full scenario was launched.

See the [reproduction notes](reproduce.md), [saved local outputs](local_predictions.zip) and [revision priorities](../../revision-priorities.md).

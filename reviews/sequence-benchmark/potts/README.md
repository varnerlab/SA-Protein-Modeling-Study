# SA and Potts on the held-out benchmark

**PNASNEXUS-2026-01356 · Internal results · 22 December 2026**

**Stochastic attention (SA) ran faster and returned far fewer close matches to its training rows. Potts reproduced natural diversity more accurately in 97 of 120 families.** The methods had similar median identity to the nearest held-out domain when starting from each output. When we started from each held-out domain, Potts provided a closer example in 91 families. The evidence supports a tradeoff between speed, training similarity and fidelity.

We added the archived pairwise Potts model to all five test partitions for each of the [120 primary and 15 supplementary families](../README.md). The [plan](plan.md) fixed the comparison after the earlier controls and before scoring Potts. We used site-specific categorical labels, retained the original training masks and saved comparison statistics. The eight historical families remain separate.

**The magnitude of the diversity difference depends on the test rows.** The [subsequent integrity check](../integrity/README.md) found 74 families with enough complete test rows. In those same families, the median extra SA error fell from 15.78 points with all eligible test rows to 4.67 points with complete rows. Potts had lower error in 45 of 74 under the restriction. The fitted outputs were unchanged.

![Of 120 families, 97 have lower diversity error with Potts. The largest reductions often coincide with high similarity to training rows. SA ran faster on all six timing folds.](comparison.png)

## What each method recovered

Values are medians across the 120 primary families. The last column gives the median of paired differences in percentage points with 95% intervals from 10,000 family bootstrap samples within the original sampling groups. The difference between method medians can differ from the median paired difference.

| Measure | SA | Potts | SA minus Potts |
|---|---:|---:|---:|
| Error in the distribution of pairwise identity | 29.75 | 5.95 | +23.73 [18.42, 25.86] |
| Output to nearest held-out domain | 56.11% | 55.31% | +0.48 [−0.43, 1.14] |
| Held-out domain to nearest output | 55.61% | 60.00% | −3.33 [−4.71, −2.34] |
| Output to nearest training row | 66.98% | 96.11% | −25.81 [−27.95, −22.54] |
| Held-out groups covered at 50% identity | 68.63% | 75.87% | −4.30 [−6.93, −0.57] |

Lower diversity error indicates a closer match to variation among held-out domains. The median within-set pairwise identity was 32.34% for held-out domains, 39.57% for Potts and 64.94% for SA. Potts also had lower average error in site frequencies in 74 families. The median excess total variation distance for SA was 2.03 points [0.64, 2.81].

The two seed-depth bands differed. With 20–50 seed rows, the median output-to-domain difference was +2.79 points [0.75, 5.37]. With 51–100, it was −1.20 [−3.71, 0.24]. Reversing the search favored Potts in both bands, by 3.73 and 3.11 points respectively. The [15 supplementary families](contrasts.csv) had median SA differences of +25.59 points in diversity error, +6.58 from outputs and −4.18 from domains. The supplement does not enter the primary estimates.

## How close were outputs to training examples?

Across all primary outputs with sufficient overlap, **63,828 of 89,388 Potts outputs (71.4%)** exceeded 90% identity to a training example, compared with **1,549 of 90,000 SA outputs (1.7%)**. The median family fractions were 94.53% and 0%, respectively. Pooling outputs and taking a family median answer different questions. The fraction varied markedly with domain length.

| Median domain length | Families | Median fraction above 90% for Potts | Families with lower error for Potts | Median extra SA error |
|---|---:|---:|---:|---:|
| 25–80 residues | 40 | 29.47% | 21 | 0.24 points |
| Above 80 through 160 | 40 | 94.53% | 36 | 22.61 points |
| Above 160 through 350 | 40 | 99.87% | 40 | 34.13 points |

The length breakdown is exploratory. We could match the two methods within two points of nearest training identity in enough folds for **only 12 families**, all in the shortest band. Each method had lower diversity error in six. These families cannot tell us how the methods compare at equal training similarity across the broader cohort.

A close match can differ from the starting row. Of 90,000 primary Potts outputs, 4,333 ended exactly at their own starting row and 6,116 matched some training row exactly. For SA, 71 exactly matched a training row. Equality covers only the retained categorical columns, including the missing-position pattern. These observations alone cannot establish memorization or convergence.

## What did the Potts run add beyond its starting rows?

In an [exploratory comparison](start-check.md), we used the actual training rows drawn at initialization, preserving repeats. Across families, the final Potts outputs gained a median 1.48 points in identity to the nearest held-out domain. Starting the search from held-out domains gave a change of −0.01 points. Diversity error increased by 2.95 points, with higher error in 97 families. The [changes by length](start_summary.csv) were largest in the shortest band, where diversity error rose by 17.28 points. These results make the training-row resampling control essential to interpreting Potts.

## What to report about speed

On the [six preselected folds](speed.csv), the optimized Potts calculation took **5.3 to 36.2 times as long as SA**, with a median paired ratio of **16.4**. Median times per fold ranged from 0.156 to 0.522 seconds for SA and 1.250 to 9.680 seconds for Potts. Each measurement included preparation, fitting and 150 outputs. We used one worker per method on the same Apple M3 Ultra and took the median of three timed runs after warm-up.

Use these measurements for the implementations tested here. The broad run used an equivalent statistical objective with a faster numerical implementation. The six cases do not support a universal speed ratio. In the revision, report the measured time alongside both diversity and training similarity. Avoid an overall superiority claim.

[Audit and replay instructions](audit.md) · [Family scores](family_scores.csv) · [Paired differences](paired.csv) · [Origin counts](origins.csv) · [Starting-row comparison](start_check.csv) · [Revision priorities](../../revision-priorities.md)

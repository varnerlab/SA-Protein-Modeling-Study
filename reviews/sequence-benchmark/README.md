# What SA preserves in 120 held-out family comparisons

**PNASNEXUS-2026-01356 · Internal results for the revision · 22 December 2026**

**For new analyses, start with the [intact natural domains and refits](intact/README.md).** The results below use the original column filter. The refit exposed excess output length and changed the proximity comparisons with the tree and Potts.

**Keep the revision open.** The broader test supports a specific tradeoff. Within the same family, stochastic attention (SA) outputs were usually closer to individual held-out domains than outputs from consensus with noise. Yet the SA outputs resembled one another too closely. Consensus with noise reproduced the distribution of natural pairwise identities more accurately in all 120 primary families.

Every family here is new to the benchmark. We refit each method five times per family, withholding different groups of natural domains each time. The [protocol](protocol.md) fixed the main comparisons after inspecting the sampling frame and before scoring. The eight historical families remain separate. We used site-specific categorical labels to evaluate identities and frequencies. This analysis includes no new structure predictions or functional measurements.

**These results describe retained alignment columns.** The [integrity review](integrity/README.md) found that filtering removed residues from 3,748 of 6,462 primary test rows. Requiring complete test rows left 74 eligible families. In all 74, SA remained closer to individual held-out domains and consensus with noise reproduced diversity better. The size of the Potts advantage was more sensitive to this restriction.

![Each point is a family. SA has greater diversity error in all 120 families. Its outputs have higher mean identity to the nearest withheld domain in 116. Both patterns persist after matching.](tradeoff.png)

## Two questions give different answers

For **diversity**, compare identities between pairs of outputs with identities between pairs of withheld domains. The error is the average absolute difference across percentiles 1 through 99. For **proximity**, find the closest withheld domain for each output and average those identities. Each calculation uses only pairs from the same fit with standard observations in at least 80% of retained columns.

The table reports median paired differences across families in percentage points. Each difference is SA minus consensus with noise. A larger diversity error favors consensus. A higher identity favors SA on proximity alone. Brackets give 95% family bootstrap intervals.

| Comparison | Families | Additional diversity error for SA | Higher nearest held-out identity for SA | Families with higher identity for SA |
|---|---:|---:|---:|---:|
| All outputs | 120 | 12.22 [11.39, 12.96] | 3.59 [3.35, 4.16] | 116 |
| Matched within 2 points | 118 | 11.28 [10.81, 11.82] | 3.08 [2.96, 3.31] | 117 |
| Matched within 1 point, exploratory | 114 | 10.96 [10.56, 11.68] | 2.92 [2.71, 3.02] | 114 |

**The pattern persists after matching.** We matched the two methods within each fit by identity to the nearest training row. The two-point comparison retained 73,865 pairs from 585 of 600 primary fits. PRY and FISNA lacked adequate overlap. Under the tighter match, the median difference in mean training identity was 0.01 points. Both matched analyses describe only the outputs with comparable training distances.

**Starting from the natural domains gives a smaller difference.** In an [exploratory reverse search](follow-up.md), each withheld domain received one vote. Among 6,393 of 6,462 domains comparable to both methods, the closest SA output was nearer on average in 102 of 120 families. The median advantage was 1.77 points [1.28, 2.04]. At the two-point match it was 1.51 points [1.31, 1.77] in 118 families, with 107 favoring SA. Nearness to a natural example alone cannot establish functionality or fidelity to the entire distribution.

## How the other controls change the interpretation

Values are medians across the 120 primary families. Each method produced 750 outputs per family across five fits. The follow-ups added a [dependence tree and two categorical profile hidden Markov model (HMM) settings](comparators/README.md), then a [pairwise Potts model](potts/README.md). Their audits report overlap losses. The median within-family identity among held-out domains was 32.34%. Subtracting the method medians need not reproduce the paired differences above.

| Method | Diversity error (points) | Within-set identity | Nearest training identity | Nearest held-out identity | Held-out groups covered |
|---|---:|---:|---:|---:|---:|
| SA | 29.75 | 64.94% | 66.98% | 56.11% | 68.63% |
| Consensus with noise | 17.70 | 50.97% | 64.79% | 52.34% | 63.30% |
| Independent column draws | 6.52 | 35.91% | 46.57% | 42.31% | 12.37% |
| Empirical profile HMM | 6.02 | 33.91% | 43.10% | 40.20% | 4.26% |
| Profile HMM with add-one smoothing | 17.09 | 15.73% | 30.57% | 27.28% | 0.00% |
| Dependence tree | 3.00 | 34.82% | 65.21% | 48.63% | 69.61% |
| Potts | 5.95 | 39.57% | 96.11% | 55.31% | 75.87% |
| Direct resampling | 1.99 | 32.30% | 100.00% | 53.01% | 79.29% |
| Resampling with reconstruction | 42.32 | 77.17% | 71.79% | 58.17% | 61.33% |
| Random convex combinations | 61.47 | 96.47% | 67.71% | 58.64% | 42.36% |

Direct resampling achieved the smallest diversity error by returning training rows. Random convex combinations had the highest nearest held-out identity but also the least internal variation. These controls show why neither metric alone identifies the best generator. The direct and reconstructed resampling controls used the same row draws. Reconstruction changed the apparent diversity substantially.

A held-out group counts as covered if any output reaches 50% identity to a member. The paired coverage difference favored SA over consensus by 2.82 points [1.30, 4.17], with 72 families higher, 31 tied and 17 lower. For per-position residue frequencies, consensus had smaller total variation distance to the held-out data in 107 families. The median gap was 2.98 points [2.41, 3.62] in its favor.

## What the paper can claim

The 60 families with 20–50 seed rows had a median SA diversity penalty of 9.59 points and a proximity gain of 2.46. In the 60 with 51–100 seed rows the corresponding differences were 14.74 and 5.13 points. These are comparisons between different families. They do not isolate the effect of increasing sample size in a given family.

**Use “small curated seed alignments.”** Even in the smaller seed band the full Pfam alignments had 138 to 95,099 entries. The cohort emphasizes families represented in multiple model organisms. The results cannot support a claim about all families with few known homologs. The 15 supplementary families, including just one disorder example, are reported separately in the [audit](audit.md).

**The dependence tree narrows the proximity claim.** Against the tree, the median SA advantage was 8.20 points starting from outputs and 0.82 starting from held-out domains. The tree reproduced diversity better in all 120 primary families. In the smaller seed band, the reverse search gave no clear advantage after matching. Show [both directions](comparators/direction.png) and retire the exclusivity claim.

**The [Potts comparison](potts/README.md) supports a speed and fidelity tradeoff.** Potts had lower diversity error in 97 families. Among comparable outputs, 71.4% of Potts outputs and 1.7% of SA outputs exceeded 90% identity to a training example. Only 12 short-domain families allowed comparison at similar training identity. Across [six timed folds](potts/comparison.png), the median ratio of Potts time to SA time was 16.4. Experimental validation, structural coverage at this scale and held-out comparisons with pretrained models remain open.

[Audit and reproducibility](audit.md) · [Family results](family_scores.csv) · [Paired differences](paired.csv) · [Uncertainty and subgroup checks](contrasts.csv) · [Revision priorities](../revision-priorities.md)

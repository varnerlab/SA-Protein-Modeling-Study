# How close is SA to the range of held-out domains?

**Internal follow-up to the [120-family benchmark](../README.md) · 22 December 2026**

**The direction of the search matters.** We compared stochastic attention (SA) with a dependence tree that learns associations between alignment columns. SA outputs averaged higher identity to their nearest held-out domain in 117 of 120 families. When we asked how close each held-out domain was to its nearest output, SA led in 71 families and the tree led in 49. The tree reproduced the distribution of natural pairwise identities more accurately in all 120 families.

Several outputs can share the same nearest domain. Giving each domain a vote checks whether the apparent advantage extends across the held-out set. We also counted a held-out group as covered if any output reached 50% identity to at least one member. SA covered more groups in 53 families, the tree covered more in 42 and the methods tied in 25. The median paired difference was zero.

![Median SA advantage over the dependence tree is 8.20 points starting from outputs and 0.82 starting from domains. In families with 20–50 seed rows, the latter difference changes sign after matching.](direction.png)

## Comparisons on identical test partitions

We added a categorical profile hidden Markov model (HMM) with empirical parameters, an add-one smoothing check on the same model and a Chow–Liu dependence tree. The tree allows each column except the first to depend on one other column. The [follow-up plan](plan.md) fixed the controls and scoring rules after the consensus results and before scoring these comparisons. The same 120 primary families and 15 separate supplementary families each had five held-out partitions.

Values are median paired differences across families in percentage points, calculated as SA minus the control. Larger diversity error means less agreement with natural variation. Larger identity means greater proximity. Brackets give 95% intervals from 10,000 family bootstrap samples within the original depth and length groups.

| Control | Families | Extra diversity error for SA | Output to nearest domain | Domain to nearest output |
|---|---:|---:|---:|---:|
| Dependence tree | 120 | 26.70 [25.10, 27.78] | +8.20 [7.45, 8.66] | +0.82 [0.12, 1.20] |
| Tree after training-identity matching | 91 | 24.81 [22.29, 25.72] | +6.16 [5.39, 6.82] | +0.60 [0.15, 1.18] |
| Empirical profile HMM | 120 | 23.03 [21.14, 24.71] | +15.26 [14.43, 16.22] | +11.69 [11.23, 12.41] |
| Profile HMM with add-one smoothing | 120 | 12.86 [10.48, 14.67] | +26.65 [25.71, 28.19] | +21.33 [19.70, 22.10] |

**Matching retained 91 families for the tree.** We paired outputs within a fit when their identities to their respective closest training rows differed by at most two points. Of 600 primary fits, 441 supplied at least 75 pairs. Twenty-nine families had fewer than three qualifying fits. Excluding those families left 43,693 matched pairs across 416 fits. SA had higher output-to-domain identity in 89 of the 91 families. The tree had lower diversity error in all 91.

**Neither HMM setting supported matching.** The empirical HMM reached at most 40 matches in a single primary fit and the smoothed version reached 10. The median paired differences in nearest training identity were +22.63 and +34.26 points, respectively. The HMM proximity gaps therefore compare outputs with very different training similarities. Because the columns use anonymous labels, these settings do not measure the performance of a standard profile with amino-acid-specific priors.

## What changes for smaller seed alignments?

In families with 20–50 seed rows, the median difference starting from each domain was −0.90 points [−1.54, −0.01]. The tree was closer in 37 of 60 families. In the 51–100 band, the difference was +2.13 [1.24, 2.57], with SA closer in 48 of 60. The bands contain different families, so this comparison cannot establish the effect of adding training data.

An [exploratory check](selection_summary.csv) separates changes in the sample from changes in the outputs. In the smaller band, restricting the analysis to the 50 eligible families reduced the tree's lead to 0.29 points. Restricting those families to the 224 accepted fits gave the tree a 0.40-point lead. With the same 1,483 domains and only the matched outputs, the difference was +0.31 [−0.29, 0.78]. There is little evidence of a consistent advantage for either method in this last comparison.

## What belongs in the revision?

Show the two search directions alongside diversity and training similarity. Median within-set identity was 32.34% for held-out domains, 34.82% for the tree and 64.94% for SA. The tree also produced more close matches to its training set. Of the outputs with sufficient overlap, 6,171 of 89,465 tree outputs exceeded 90% training identity, compared with 1,549 of 90,000 for SA. These counts describe similarity over the compared positions. They cannot establish exact sequence duplication or biological function.

Keep the [consensus, independent-column and resampling controls](../README.md) in the main comparison. The finding that SA outputs tend to lie near individual examples is compatible with substantial underrepresentation of natural diversity. The tree results give no basis for claiming that SA covers more of the family. The [subsequent Potts comparison](../potts/README.md) reports training similarity and measured runtimes.

[Audit and replay instructions](audit.md) · [Family scores](family_scores.csv) · [Paired differences](paired.csv) · [Intervals, depth bands and supplement](contrasts.csv) · [Revision priorities](../../revision-priorities.md)

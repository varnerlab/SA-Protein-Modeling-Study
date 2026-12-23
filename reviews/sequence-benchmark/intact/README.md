# Intact natural domains change the benchmark

**PNASNEXUS-2026-01356 · Exploratory follow-up · 22 December 2026**

**Use the [verified natural domains](#which-records-can-we-use) for new work. Hold off on folding outputs from the full alignment.** After we restored the natural intervals and refit the models, stochastic attention (SA) filled many positions where most natural rows had gaps. Of 90,000 primary SA outputs, 70,987 (78.9%) were longer than the longest eligible seed in their family. Counting all original seeds, including those set aside, gives 70,181 (78.0%). These comparisons describe the sampled seed intervals. They cannot establish the maximum possible domain length in nature.

## Why are the outputs longer?

In the [archived representation](../../../code/src/Protein.jl), an alignment gap has zero in all 20 channels. The decoder calls a gap only when the largest reconstructed channel is below 0.0000000001. A small positive value above that threshold can therefore turn a rarely occupied position into an observed label. The original column filter hid much of this behavior by removing those positions before fitting.

![In sparsely occupied columns, SA and consensus with noise fill far more positions than the training rows. The ratio of median SA to natural length generally rises with the gap fraction.](occupancy.png)

For columns observed in at most 10% of training rows, [direct counts](support.csv) gave 3.9% occupancy in training, 84.6% for SA, 80.1% for consensus with noise and 4.2% for direct resampling. We divided the total occupied cells by the total available cells in each group across 600 primary fits. The [length check](lengths.csv) verified these totals against each output's self-comparison. Consensus with noise also exceeded the longest eligible seed in 70,234 outputs. Direct resampling never did.

Across families, the median ratio of median SA length to median natural length was 1.24. In the 37 alignments with at least 30% gaps before filtering, the median ratio was 1.64. In the other 83 it was 1.15. These results suggest a limitation shared by methods that reconstruct labels across the entire alignment. Trimming outputs to a preferred length would conceal the discrepancy.

## Which records can we use?

| File | Rows | Scope |
|---|---:|---|
| [Primary](data/primary.fasta) | 6,451 | 120 families, original five partitions |
| [Supplement](data/supplement.fasta) | 557 | 15 additional families, reported separately |
| [Historical](data/historical.fasta) | 918 | Eight earlier families, separate from the benchmark |
| [Structural controls](data/controls.fasta) | 376 | Subset of the historical file, with a [prediction crosswalk](data/controls.csv) |

The [ledger](data/ledger.csv) accounts for all 7,938 original intervals. Each FASTA identifier gives the versioned family, original one-based seed row and domain name with coordinates. We removed alignment gaps, retained every residue and checked each interval against its source length and hash. The [12 exceptions](data/exceptions.csv) contain X, U or B outside the benchmark alphabet. We kept those records in the source archives and excluded whole rows from both training and testing. No family or partition was replaced.

The [second local Pfam archive](../integrity/full.csv) corroborated all positions of 6,583 of the 7,008 eligible benchmark rows. It covered part of 223 rows and none of 202. No comparable residue disagreed. Both archives come from Pfam, and we could not independently authenticate the local copies with the distributor. These checks establish fidelity to the local seed records. They cannot verify biological annotation or function.

**Historical predictions stay attached to their actual inputs.** Of the 376 controls, 214 matched their source and 162 lost 1,047 residues in total. The restored WEE1 domain has 271 residues. The prediction on 243 residues remains a [filtered-input comparison](../../evidence-audit/controls/natural.md). All 162 different inputs need fresh predictions before they can enter an intact structural comparison. Use a common predictor implementation across methods. The [Transformer index](data/archived_msat_ids.csv) gives all 1,200 archived records unique family and file-order keys, including six files with repeated headers. The provenance of the submitted Defensin_beta value [remains unresolved](../../evidence-audit/README.md).

## Which comparisons changed?

We refit all ten methods on every eligible training row and every column with at least one training observation. For the primary panel, all 874,288 test residues and 3,497,152 training observations entered the accounting. Of the test residues, 3,020 in 556 domains had no training observation in that column. They remained in the identity denominator. We found no shared accession, exact interval or close pair across a partition boundary under the [original grouping rule](../../evidence-audit/controls/holdout.md).

For this [follow-up](plan.md), identity is the percentage of matches over positions occupied in **either** aligned row. A residue opposite a gap lowers identity. Two gaps earn no credit. The [original analysis](../README.md) used shared observations on retained columns. To isolate the effect of refitting under the new rule, we also rescored the earlier outputs against the same intact domains. The refit changes both the column mask and which training rows enter.

The table shows the median of the 120 family differences, each calculated as SA minus the control in percentage points. **A positive error difference favors the control. A positive identity difference favors SA.** The forward search starts with each output and finds its closest held-out domain. The reverse search starts with each held-out domain and finds its closest output from that fit.

| Control | Extra SA diversity error, earlier fits | Extra SA diversity error, refit | Forward, earlier fits | Forward, refit | Reverse, refit |
|---|---:|---:|---:|---:|---:|
| Consensus with noise | +12.37 | +10.54 | +3.43 | +2.44 | +0.99 |
| Dependence tree | +28.54 | +25.42 | +8.49 | +0.29 | −7.01 |
| Potts | +25.91 | +21.02 | +1.05 | −8.04 | −11.97 |

**The proximity result depends on the control.** Relative to consensus, SA had higher forward identity in 113 families and higher diversity error in all 120. Against the tree, the forward difference was +0.29 points with a 95% family bootstrap interval of −1.68 to +1.42. In reverse, the tree had higher identity in 107 families. Potts reproduced diversity better in 93 families, but 65,478 of 90,000 Potts outputs exceeded 90% identity to a training row, compared with 607 for SA.

The [paired summary](summary.csv) includes the 55 primary families with standard labels and complete corroboration of every original interval. In that subset, the extra SA diversity errors were +10.36, +23.50 and +16.55 points against consensus, the tree and Potts. In the 15 supplementary families, the corresponding differences were +10.28, +29.26 and +28.72.

We also scored only shared positions when they covered at least 80% of each row. This kept 36,126 of 39,364 natural test pairs, but only 62,092 of 90,000 SA outputs had a qualifying test neighbor. The forward comparison with the tree then favored SA by 3.82 points across 111 families. The loss of coverage matters when comparing that number with the result for all 120.

## Is there a natural covariation signal to test?

Yes, though much of the apparent agreement survives shuffling. Across primary families, the median correlation between training and test mutual information after average product correction was 0.431. The median shuffled reference was 0.357. The median of the paired differences was 0.066, with a 95% family bootstrap interval of 0.060 to 0.073. In 119 families the observed correlation exceeded the median of the shuffles. In 118 it exceeded their 97.5th percentile.

The [reference check](reference_summary.csv) uses natural domains only. The next comparison should ask how much of that excess agreement SA and the profile model recover, including refits on shuffled training data. Keep any claim about coupling out of the paper until that comparison is complete.

[Checks and replay](audit.md) · [Family results](family.csv) · [Paired comparisons](paired.csv) · [Revision priorities](../../revision-priorities.md)

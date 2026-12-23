# What the alignment filter changes

**22 December 2026 · Retrospective check of archived results**

In all 600 fits with the original filter, each stochastic attention (SA) output had exactly one residue per retained column. This gave one length per fit, which could change when a different group was held out. All 90,000 outputs fell within the observed range for their family. Within 566 of the 600 splits, the held-out domains varied in length while the SA outputs had a single length.

| Comparison | Eligible natural domains | SA outputs | Below family minimum | Above family maximum |
|---|---:|---:|---:|---:|
| [Original eight families](historical.csv), inputs to structure prediction | 918 | 400 | 0 | 0 |
| [120 families](families.csv), original filter | 6,451 | 90,000 | 0 | 0 |
| Same 120 families, expanded alignment | 6,451 | 90,000 | 0 | 70,987 |

For each family the range spans **all eligible complete seed domains**, pooling training and test rows. It describes observed lengths only. The eight historical families used their training domains as the reference. The two predictors received the same 50 SA inputs per family. We counted each input once after matching its length and sequence hash. All 400 inputs were within two residues of their family median.

The [expanded refit](../intact/README.md) changed both the training rows and the columns included. It kept every column occupied by any eligible training row. The [99.96% figure](../followup/README.md) counts gaps filled during reconstruction of resampled training rows in that setting. It measures neither the fraction of acceptable outputs nor the probability of folding.

## How often is an intact control available at the same length?

For each original filtered fit, we counted complete held-out domains whose length equaled the SA output length for that split. The [coverage table](coverage.csv) identifies 1,781 such domains out of 6,451. At least one match existed in 392 of 600 splits. Across the 120 families, 52 had matches in all five splits, 55 in some splits and 13 in none.

Keep all eligible intact controls in the main comparison. Use exact length matching as a separate check and report which families it excludes. Length alone says nothing about the availability of a suitable experimental structure. The [archive](../reference-2026-12-22/README.md) contains anonymous pair counts for this benchmark, so these counts establish no structural result.

## Do the seven families with nonstandard residues drive the comparison?

The original filtered fits included [11 training rows with X or U](../integrity/README.md) across seven families. Each row entered four training splits. The [rescoring](../intact/plan.md) used only complete held-out domains with standard residues. We also excluded all seven affected families from the summary, leaving 6,094 natural domains across 113 families. We chose this additional check after inspecting the data.

| Original filtered outputs vs consensus with noise | All 120 families | Remaining 113 |
|---|---:|---:|
| Families where SA had higher mean identity to the closest held-out domain | 115 | 108 |
| Median SA advantage in that identity, percentage points | 3.43 | 3.42 |
| Families where consensus had lower diversity error | 120 | 113 |
| Median excess diversity error for SA, percentage points | 12.37 | 12.57 |

The [paired differences](differences.csv) subtract each control from SA within each family. Forward identity starts from each output. Reverse identity starts from each held-out domain. Both count positions occupied by either row. Diversity error measures the mean absolute difference between output and held-out pairwise identity percentiles, from the 1st to the 99th. Lower error means a closer match to the natural distribution.

## Reproduce the check

Run `python -B code/analysis/sequence_benchmark/length_check.py` from the repository root to verify all four tables. The [script](../../../code/analysis/sequence_benchmark/length_check.py) verifies the archived count files against the fit hashes, reads lengths from self-comparisons and checks family totals against the [rescoring table](../intact/family.csv). The view names `previous_union` and `intact_union` identify the original filtered fits and expanded refits, respectively. Both use the same complete test domains. The flag marks a family with at least one excluded primary row.

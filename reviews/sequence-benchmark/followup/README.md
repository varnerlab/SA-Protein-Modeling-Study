# What the intact benchmark supports

**PNASNEXUS-2026-01356 · 22 December 2026 · Exploratory secondary analysis**

**Keep the comparison of proximity and diversity. Limit the claim to statistical agreement on aligned domains.** In the 120 primary families, stochastic attention (SA) usually found closer individual held-out examples than consensus with noise at comparable training similarity. Consensus matched the natural distribution of pairwise identities more accurately in every family. Both methods frequently filled gaps that were present in the natural domains.

The [reference snapshot](../reference-2026-12-22/README.md) preserves the original filtered study and the [intact refit](../intact/README.md). We kept the archived decoder fixed and counted every position occupied in either member of a pair. This prevents an extra label opposite a gap from disappearing from the comparison. Keep the original filtered results separately labeled. The [analysis decisions](plan.md) were recorded after the gap audit and before these secondary comparisons.

## How much can reconstruction explain?

The archived control drew training rows with replacement. We compared two records for each of the 90,000 primary draws. One kept the original row. The other passed its stored representation through the archived reconstruction, with no SA dynamics. Of 4,711,957 gaps in training-supported columns, **4,710,248 became occupied**. The reconstructed row was longer in 84,048 draws and shorter in none. Even at positions occupied on both sides, 36.3% of original labels changed. Only 139 rows were reproduced exactly.

![The archived reconstruction fills 99.96% of gaps in directly resampled training rows. After matching for training similarity, SA has higher diversity error in all 120 families and higher nearest test identity in 119.](reconstruction.png)

Two operations matter. Principal component analysis reduces the number of coordinates, and the archived code rescales each row of centered scores to unit length. Reconstruction adds the mean back to the scaled scores in the original coordinate system. A position with zero in every original channel can then have a positive reconstructed value. The decoder reports a gap only if every channel is below its cutoff of 0.0000000001.

The [independent calculation](projection.csv) isolates the two effects on these same training rows. Keeping all components at the original scale preserved every gap. Reducing the components alone filled 76.18% of gaps. Scaling to unit length with all components filled 100%. The archived combination filled 99.96%. This explains why the discrepancy can arise even before sampling. It does not establish how a different decoder would perform. The [fold](gap_folds.csv), [family](gap_families.csv) and [panel](gap_totals.csv) counts keep training draws separate from SA outputs.

## What survives matching on training similarity?

We paired outputs within each fit by identity to their nearest training row, allowing at most two percentage points of difference. Families needed at least 75 pairs in each of three or more qualifying splits and at least ten natural test pairs. The table reports median family differences in percentage points, SA minus control. A positive error difference favors the control. A positive identity difference favors SA. Forward identity starts from each output and reverse identity starts from each held-out domain.

| Control | Families | Matched pairs | Extra diversity error | Forward identity difference | Reverse identity difference |
|---|---:|---:|---:|---:|---:|
| Consensus with noise | 120 | 77,562 | +10.38 | +2.30 | +0.93 |
| Dependence tree | 72 | 36,426 | +21.52 | +2.04 | −2.44 |
| Empirical profile | 13 | 6,815 | +16.01 | −2.31 | −4.85 |
| Profile with add-one smoothing | 1 | 579 | −5.95 | −6.32 | −8.42 |
| Potts | 4 | 1,542 | −2.96 | −1.71 | +1.33 |

For consensus, the 95% family bootstrap interval was +9.80 to +11.27 for extra diversity error and +2.04 to +2.51 for forward identity. Tightening the tolerance to one point left 118 families, with median differences of +10.50 and +2.14 points. The two-point comparison gave the same directions in both depth bands and in the 15 supplementary families. The four families qualifying against Potts were all in the shortest length band. The [matching log](matches.csv) and [paired results](matched.csv) show why those four cannot represent the entire panel.

## What happens at individual positions?

A held-out group is covered when any output reaches 50% identity to any member. Label error is total variation between observed category frequencies, averaged over positions observed in both sets. Occupancy error is the root mean squared difference in how often positions are occupied, including positions observed only in testing. Values are medians across the 120 primary families before matching. Lower errors indicate closer agreement. The [full table](secondary.csv) includes all ten methods and the denominators.

| Method | Groups covered | Label error (points) | Occupancy error (points) |
|---|---:|---:|---:|
| SA | 30.22% | 44.13 | 37.12 |
| Consensus with noise | 27.39% | 41.13 | 35.25 |
| Empirical profile | 0.00% | 39.96 | 7.62 |
| Dependence tree | 61.29% | 39.07 | 6.20 |
| Potts | 70.31% | 41.46 | 7.35 |
| Direct resampling | 75.00% | 39.00 | 6.03 |

The empirical profile covered no groups in at least half the families. Across all families combined, it covered 1,109 of 5,975 groups. The median paired difference in coverage between SA and consensus was zero. Subtracting the two separate medians in the table gives a different result. The [summary](summary.csv) includes paired differences, counts by direction and intervals.

## What did Potts add beyond its starting rows?

Of 90,000 primary Potts observations, 4,465 ended at their exact starting row and 6,577 matched some training row exactly. The [within-chain comparison](starts.csv) preserves repeats and uses each chain's own start. From start to finish, median forward identity increased by 0.76 points, reverse identity decreased by 0.78 points and diversity error increased by 3.77 points. Error increased in 100 families. This comparison helps explain the strong performance of resampling. It cannot diagnose convergence.

## Does SA recover covariation beyond the controls?

**Drop the claim that SA recovers physical coupling.** We compared the pattern of mutual information across column pairs with the corresponding pattern in withheld domains. Average product correction (APC) reduces the contribution from columns with high average mutual information. SA retained a small advantage over the shuffled training fits after correction. The empirical profile hidden Markov model (HMM) had higher corrected correlation than SA in 80 families.

| Correlation with natural test data | Raw | After APC |
|---|---:|---:|
| Natural training rows | 0.556 | 0.431 |
| Empirical profile HMM | 0.425 | 0.343 |
| SA | 0.169 | 0.297 |
| SA fitted to shuffled training labels | 0.131 | 0.294 |

The table shows medians across families. The median **paired** SA difference from the shuffle control fell from +0.0406 before correction to +0.0047 afterward, with a 95% family bootstrap interval of +0.0032 to +0.0074 after correction. SA exceeded the shuffled median in 79 families. Its paired difference from the profile HMM was −0.0197 after correction, with an interval of −0.0302 to −0.0100.

We compared each unshuffled fit with nine refits that preserved the position of every training gap and the frequencies of the observed labels. This evaluates the effect of disrupting associations among observed labels while retaining the missing-data pattern. The 15 supplementary families had a median corrected difference of −0.0015 against the shuffles. These results describe correlations with a noisy reference from 4 to 20 held-out rows per split. The [summary](association_summary.csv), [family estimates](association_family.csv), [split scores](association_folds.csv) and [individual repetitions](association_runs.csv) distinguish the new training shuffles from the earlier natural reference check.

## How fast were these implementations?

Across the [six timing cases](speed.csv), Potts took **5.4 to 44.4 times as long as SA**, with a median paired ratio of **21.9**. Each case included preparation, fitting and 150 observations. Median times ranged from 0.060 to 0.249 seconds for SA and 0.880 to 11.064 seconds for Potts. All [36 measured repetitions](times.csv) reproduced the archived comparisons.

The earlier 16.4 ratio applies to the [filtered timing panel](../potts/speed.csv). The selection rule uses the training width, so refitting changed the cases selected. The difference between the two ratios cannot tell us how much the cleanup changed execution speed. Report 21.9 only for the six intact cases on the Apple M3 Ultra used here.

**Recommendation for the revision.** Report the speed, proximity and diversity tradeoffs together with the reconstruction failure. Preserve the distinction between the original analysis and these follow-ups. Leave further folding on hold. The restored natural controls do not repair predictions originally made on shortened inputs.

[Checks and replay](audit.md) · [File checksums](checksums.csv) · [Revision priorities](../../revision-priorities.md)

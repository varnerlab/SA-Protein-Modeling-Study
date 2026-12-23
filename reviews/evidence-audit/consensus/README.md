# Consensus with noise reproduced family diversity more closely

**PNASNEXUS-2026-01356 · 22 December 2026 · Internal decision memo**

**Pause the expansion.** Consensus with noise gave a closer match to the stored family's diversity in all seven families with enough comparable outputs. The median reduction in error was **9.42 percentage points**. Stochastic attention (SA) did better in WW, where only 41 of 150 outputs per method could be matched. The [comparison plan](../consensus-comparison.md) required 75.

I would drop the claim that SA uniquely balances novelty and fidelity. I would also stop the proposed folding campaign. A Nexus revision needs a contribution beyond the earlier SA paper that holds up to this control. If the case for revision rests on SA's advantage here, I would withdraw the submission. A narrower comparison of what the methods preserve and where they fail remains worth discussing with the coauthors.

## What changed after matching?

We paired outputs within each family by how similar they were to their nearest stored sequence. The two identities in a pair could differ by at most two percentage points. We then asked how similar the outputs of each method were **to one another**. The reference was the distribution of identities between different rows of the stored alignment. Every comparison had standard residues in both rows for at least 80% of the alignment.

For each method, the error is the mean absolute gap from the stored distribution across percentiles 1 through 99. Lower is better. The difference below is control error minus SA error, so **negative values favor consensus with noise**. Each family has equal weight in the decision.

![The control had lower error in all seven eligible families. WW had a positive difference for SA but only 41 pairs.](diversity.png)

| Family | Matched pairs | SA error | Control error | Difference | 95% bootstrap interval |
|---|---:|---:|---:|---:|---:|
| RRM | 107 | 25.33 | 9.51 | −15.82 | −17.20 to −14.02 |
| Pkinase | 143 | 36.26 | 21.25 | −15.02 | −16.08 to −14.17 |
| SH3 | 95 | 18.05 | 6.40 | −11.65 | −13.30 to −9.85 |
| PDZ | 122 | 22.82 | 13.40 | −9.42 | −11.37 to −8.19 |
| Kunitz | 99 | 10.64 | 3.80 | −6.84 | −8.01 to −5.41 |
| Defensin_beta | 130 | 13.67 | 7.77 | −5.89 | −7.27 to −4.12 |
| zf-C2H2 | 79 | 3.43 | 0.65 | −2.78 | −4.39 to −1.56 |
| WW (exploratory) | 41 | 1.74 | 5.66 | +3.92 | +1.36 to +5.20 |

Errors, differences and intervals are in percentage points. Differences use unrounded errors. The [intervals](uncertainty.csv) come from 2,000 resamples per family, drawing whole SA chains and individual control outputs and repeating the matching. They condition on the stored data and include resamples with fewer than 75 pairs. The match count fell below 75 in 30.25% of resamples for zf-C2H2, 0.6% for SH3 and 100% for WW. It never fell below 75 in the other five families.

**Pkinase shows why distance and diversity need separate measurements.** Among the 143 pairs, mean identity to the nearest stored sequence was 54.2% for SA and 55.2% for the control. Median identity *within* each set was 64.5% for SA, 49.2% for the control and 27.8% for the stored family. Both methods produced sets with less variation than the reference. The control came closer.

## Does the decision depend on the analysis?

- **Matching.** The same seven families favored the control before matching and under the tighter one-point limit. The tighter comparison gave a median difference of −9.41 points. With the primary limit, omitting one eligible family at a time gave medians from −10.54 to −8.13. The [pilot criteria](decision.csv) required at least six eligible families, a median of +2 points or more and a positive median after every omission. Only the family count passed.
- **Position-specific frequencies and covariation.** The control was closer to the stored frequencies in six of the seven eligible families. SA was closer in zf-C2H2 by 0.88 points of average total variation distance. After average product correction, SA had higher covariation correlations in four of seven, with differences ranging from +0.0004 to +0.044 in those four. The largest difference in either direction favored the control in Pkinase by 0.166.
- **Novelty and composition.** For all 150 outputs per family, projecting the final sequences into the same principal component space reduced the control's mean novelty in every family. Its mean still exceeded SA's in all eight. Each method met both criteria in six families, with composition divergence below 0.05 and mean nearest-neighbor identity inside the stored range. Neither had an exact stored match. One SA output and zero controls exceeded 90% identity to a stored sequence.

This comparison uses eight selected families, the alignment-filtered training data and one historical setting per method. It measures how well the two runs reproduce those data. It cannot determine performance on unseen families, folding quality or biological function. SA also did better on the full WW sample, but the two methods differed by 12.6 points in mean identity to the nearest stored sequence before matching.

## Evidence and reproducibility

The [historical replay](replay/checks.csv) reproduced all 96 values exactly across 16 rows, including standard errors. The original individual control records were unavailable, so row-by-row agreement with the historical run cannot be checked. The [replay directory](replay/) contains reconstructed records, pre-decoding vectors, identifiers, final-sequence novelty and run settings. A second run under the same environment produced identical bytes for all 19 CSV files. An independent calculation using exact fractions verified the matching objectives for both limits in all eight families. Direct character comparisons reproduced all 24 diversity comparisons.

The [methods](methods.md) explain the matching, secondary measures and uncertainty. The [summary](summary.csv) gives counts, residual imbalance and differences. The [per-method results](measures.csv), [stored ranges](stored.csv), [matched indices](pairs.csv) and [percentiles](percentiles.csv) provide the underlying comparisons. The [input inventory](inputs.csv) records file hashes.

Run the [audit scripts](../../../code/analysis/archive_audit/) from the project root with Julia 1.13.5 and the pinned project environment in [Manifest.toml](../../../code/Manifest.toml). The Python stages use the pinned environment in [requirements.txt](../../../code/analysis/requirements.txt), which specifies Python 3.12.13, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. The replay checks the archived source and summary hashes and stops if a historical value differs by more than 10⁻¹⁰. The commands write only the comparison outputs in this folder.

This comparison was first produced on Julia 1.12.7 with NumPy 1.26.4 and SciPy 1.13.1, then repeated on the pinned environment above. The Julia replay verified all 96 historical values with a maximum absolute error of zero under both. Across the Python outputs the largest relative difference in any cell is 1.6×10⁻¹², against the 10⁻⁸ tolerance the replay enforces. The independent checker confirmed the same 16 exact assignments, the same 24 diversity comparisons and the same two spending decisions. The recorded Julia and BLAS versions in [settings.csv](replay/settings.csv) and the input digests in [inputs.csv](inputs.csv) differ by design, because they record the environment itself.

```sh
julia --project=code --startup-file=no code/analysis/archive_audit/replay_consensus.jl
python3 -B code/analysis/archive_audit/match_consensus.py
python3 -B code/analysis/archive_audit/verify_consensus.py
python3 -B code/analysis/archive_audit/plot_consensus.py
```

# What survives the archive checks?

**PNASNEXUS-2026-01356 · Internal decision memo · 22 December 2026**

**Follow-up completed.** The [matched comparison](consensus/README.md) favored consensus with noise in all seven families with sufficient overlap. I recommend pausing expansion. The original rationale for running the comparison follows.

## Decision before the comparison

**Keep the revision open for one more comparison.** Stochastic attention (SA) rarely produced close matches to the stored sequences, even where the archived Potts run did so frequently. Yet SA outputs were more similar to one another than the stored sequences were in every family. That tradeoff is worth investigating. I would drop the claim that SA alone balances novelty and fidelity.

**Before expanding the benchmark**, compare SA with the “consensus with noise” baseline using the same scoring rules on final sequences. In the [submitted tables](../codex-rebuild-plan-review-3.md), each method met the composition and nearest-neighbor criteria in six of eight families. The original comparison measured novelty at different stages. Only summary scores survive for the control. The question is whether SA captures more family variation than this simple alternative at comparable distances from the stored sequences.

- If SA has a meaningful advantage, test that finding on independent, naturally small families before making it the basis of a Nexus revision. Define the natural holdout and decide how to count unsuccessful comparisons before fitting anything.
- If the control matches SA, stop the large folding campaign before it starts. Consider a narrower comparative paper if the limitations and tradeoffs add enough to the earlier SA paper. Otherwise, withdraw this submission.

## Distance from stored sequences and diversity within a set

The [scope](scope.md) covers eight selected families, each with 150 outputs per method. “Stored” means the alignment-filtered sequences used in the study. They are training data. SA here means generation, with retrieval reported separately in the tables.

In the original alignment, **1 of 1,200 SA outputs and 309 of 1,200 Potts outputs** exceeded 90% identity to at least one stored sequence over at least 80% of alignment columns. PDZ accounted for 136 Potts matches and Pkinase for 150. The other six families together accounted for 23. These counts describe the archived runs. Close similarity alone cannot establish memorization.

For [identity](data/identity.csv), both sequences must have a standard amino acid at a position for it to count. Coverage is the fraction of columns that meet this rule. The original comparison retains internal gaps and restores trailing gaps omitted by the Potts writer. I added coverage thresholds as sensitivity checks. Without a minimum the counts were unchanged. Requiring 90% coverage gave 1 of 1,200 eligible SA outputs and 301 of 1,189 eligible Potts outputs.

**Pkinase illustrates the tradeoff.** Mean identity between pairs within a set was 28.3% for stored sequences, 64.5% for SA and 29.8% for Potts. Mean identity to the closest stored sequence was 54.1% for SA and 98.7% for Potts. Even the lowest such identity for SA (47.0%) exceeded the highest identity between two different stored sequences (44.4%). Across all eight families, mean pairwise identity was higher within SA than within the stored set under both alignment methods.

## How the other baselines compare

Some methods lacked original alignment coordinates. To compare all methods, I aligned every group, including stored sequences, to the same archived family profile using `hmmalign`. Only profile match columns enter the comparison. The profile was built from family data, so this is a sensitivity check. The last column counts outputs exceeding 90% identity on a comparison covering at least 80% of these columns. The denominator counts outputs with at least one comparison meeting the coverage requirement. For Pkinase, only 8 of 150 MSA Transformer outputs qualified.

| Method | Families with composition divergence below 0.05 | Exact stored matches in 1,200 outputs | Above 90% identity / eligible on common profile |
|---|---:|---:|---:|
| SA generation | 7 of 8 | 0 | 1 / 1,200 |
| Potts | 7 of 8 | 14 | 298 / 1,186 |
| Profile hidden Markov model (HMM) | 8 of 8 | 0 | 0 / 1,120 |
| EvoDiff | 8 of 8 | 0 | 2 / 1,080 |
| MSA Transformer | 8 of 8 | 0 | 1 / 853 |

Composition and exact matches use [saved sequences](data/composition.csv) with gaps and nonstandard symbols removed. Composition divergence is the Kullback–Leibler divergence from pooled stored frequencies to pooled method frequencies, with the original smoothing. Lower values indicate closer overall amino acid usage. A comparison of frequencies at individual positions remains open.

Removing padding and truncation reverses two Figure 3 comparisons for Pkinase. EvoDiff drops from 0.1734 to 0.0133 and MSA Transformer from 0.0519 to 0.0084. SA stays at 0.0350. The historical calculation on all 150 outputs reproduces 23 of 24 Figure 3 baseline values. The Defensin_beta MSA Transformer value matches the first 111 records. Which snapshot supplied the figure remains unclear. Six Transformer files reuse headers for distinct sequences, so the audit retains all records in file order.

## How much covariation survives correction?

The [covariation check](data/covariation.csv) reproduces all eight original SA correlations in Table S17. It estimates mutual information using rows with valid residues at both positions, adding 1/20 to each joint count. Average product correction subtracts the product of the two off-diagonal row means divided by the overall off-diagonal mean. I retained negative values and computed Pearson correlations between the upper triangles of the stored and output matrices.

To check how much agreement survives disruption of column pairings, I independently reordered the 30 five-output chains at each column 99 times. After correction, SA exceeded the 97.5th percentile of these output shuffles for six families in the original alignment. Five also cleared it on the common profile, namely RRM, SH3, PDZ, Pkinase and Defensin_beta. Kunitz cleared it only in the original alignment. WW and zf-C2H2 cleared it in neither.

SA exceeded Potts in four families on the original alignment and two on the common profile. It exceeded the HMM in six on the common profile. For Pkinase on that profile, the corrected correlation was 0.465 for SA, 0.441 for the median shuffle and 0.877 for Potts. The shuffle comparison is descriptive. It cannot establish functional coupling or replace a corrected analysis of the shuffled **input** control in Table S17. The latter requires the missing individual outputs.

## What the assays support

The [single-substitution assays](data/assays.csv) measure specific substitutions in experimental reference proteins. One event is an occurrence of a measured, nonconsensus residue in an SA output. Against equally weighted tested alternatives at the same position, the observed tolerance rate was 7.41 percentage points higher for PDZ and 15.59 points higher for SH3. Three of 45 mapped SH3 positions had different reference residues in the chicken alignment and human assay. Excluding the 212 affected events raised the SH3 difference to 16.46 points. All 79 PDZ reference positions agreed.

I also weighted tested nonconsensus alternatives by their frequencies in the stored alignment at each retained position. The last two columns show differences in tolerance rates against that comparator, in percentage points.

| Family | Events | Distinct position and residue pairs | Per occurrence, with 95% chain interval | Each distinct pair once |
|---|---:|---:|---:|---:|
| PDZ | 4,313 | 415 | +1.91 [1.44, 2.39] | −0.54 |
| SH3 | 2,184 | 205 | +4.33 [3.50, 5.15] | −0.49 |

The positive difference depends on how often substitutions recur. Counting each distinct pair once asks about the breadth of the measured choices and gives no positive difference. The intervals resample 30 whole chains 10,000 times with the alignment, mapping and assay results fixed. They describe sampling variation only. Neither comparison measures the function of a complete SA output.

## Two results that reproduce

- **Critical inverse temperature.** [Leaving out one family at a time](data/scaling.csv), the square root of the principal component dimension reproduced the archived predictions with predictive R² of 0.928. Root mean squared error was 0.195 versus 0.828 for the training mean. A post hoc comparison with the logarithm of the stored sequence count gave R² of 0.933 and error of 0.188. Eight families with four distinct target values support an empirical association. They cannot distinguish a unique scaling law. The 25 WW subsamples were excluded.
- **Historical structures.** [All 32 ESMFold summaries](data/gate_a.csv) reproduced within 10⁻⁸ for means and sample standard errors, with exact counts above each threshold. The [observation table](data/historical_observations.csv) contains 1,576 ESMFold records from 1,272 distinct sequences and 776 matched AlphaFold2 predictions. Checking the complete identifier and coordinate sequence recovered the Pkinase record `PF00069_stored_2` in the data archive. Bootstrap inputs could be checked for membership only. These scores retain all-atom confidence and whole-chain references. The [domain review and intact natural controls](../rebuild-plan-v3.md) remain open.

## Reproduce the audit

Run the [scripts](../../code/analysis/archive_audit/) from the repository root with the pinned environment in [requirements.txt](../../code/analysis/requirements.txt), which specifies Python 3.12.13 and NumPy 2.5.5. I also used HMMER 3.4 with `hmmalign` on the path, and the bundled macOS TM-align executable. The replay passes the prediction first and the reference second, using the default five-decimal output. No new sequences or structures were generated.

```sh
python3 -B code/analysis/archive_audit/replay_structures.py
python3 -B code/analysis/archive_audit/compare_sequences.py
python3 -B code/analysis/archive_audit/check_evidence.py
python3 -B code/analysis/archive_audit/verify.py
```

The three analysis scripts replace only the audit CSVs. A second run reproduced all ten files byte for byte. The verifier checks input hashes against the [structure](data/structure_inputs.csv), [sequence](data/sequence_inputs.csv) and [assay and scaling](data/evidence_inputs.csv) inventories, tests the information calculation against direct probabilities, and checks gap handling and reported counts.

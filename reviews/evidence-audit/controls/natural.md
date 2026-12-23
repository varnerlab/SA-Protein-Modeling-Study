# How much of the structural difference could filtering explain?

**Internal sensitivity analysis · Archived predictions only**

The [restored control file](../../sequence-benchmark/intact/data/controls.fasta) contains the original intervals for all 376 controls. The [crosswalk](../../sequence-benchmark/intact/data/controls.csv) identifies which predictions used a different sequence. The comparisons below use the archived inputs throughout.

ESMFold and AlphaFold2 predictions for stochastic attention (SA) outputs had higher mean structural similarity to the reference domain than predictions for stored inputs in all eight families. We measured similarity with the template modeling score (TM-score). Comparing the stored inputs with the [original seed alignments](../../../code/pfam-families/data/) showed that 162 of 376 controls lost a total of 1,047 residues before folding. Keeping only the 214 unchanged domains leaves seven families to compare. Requiring equal length as well leaves 102 controls in six families.

![Two panels compare mean TM-score differences against all, intact and equal-length intact controls. RRM moves close to zero at equal length. PDZ and Pkinase lack equal-length intact controls.](subgroups.png)

## What happens when we restrict the comparison?

Within each predictor and family, the comparisons use the same 50 SA generation predictions. Each difference is the SA mean minus the control mean. The primary TM-score uses the observed length of the reference domain. The [full table](subgroups.csv) also reports scores normalized by predicted length, the fraction of each structure aligned and mean confidence at the alpha carbon (Cα). No additional significance tests were run on these subsets.

| Family | Intact / stored | ESMFold vs intact | AlphaFold2 vs intact | Intact at SA length | ESMFold at SA length | AlphaFold2 at SA length |
|---|---:|---:|---:|---:|---:|---:|
| RRM | 33 / 50 | +0.0541 | +0.0565 | 10 | +0.0009 | +0.0073 |
| SH3 | 30 / 50 | −0.0072 | +0.0168 | 6 | −0.0053 | +0.0202 |
| WW | 49 / 50 | +0.0301 | +0.0642 | 9 | +0.0272 | +0.0442 |
| Kunitz | 35 / 50 | +0.0131 | +0.0099 | 33 | +0.0124 | +0.0086 |
| zf-C2H2 | 15 / 50 | +0.0018 | −0.0136 | 15 | +0.0018 | −0.0136 |
| PDZ | 8 / 44 | +0.0754 | +0.0759 | 0 | — | — |
| Pkinase | 0 / 37 | — | — | 0 | — | — |
| Defensin_beta | 44 / 45 | +0.0121 | +0.0329 | 29 | +0.0078 | +0.0331 |

**Length matching changes the interpretation of RRM.** Against all 50 stored rows, the ESMFold difference was +0.0744. Among 17 stored rows at the SA length it was +0.0438. Seven of those 17 had lost residues. Restricting the comparison to the ten intact equal-length rows brings the difference to +0.0009. The three estimates describe different groups of proteins.

**PDZ and Pkinase have the least support for a comparison at equal length.** All six PDZ controls with the generated length had lost residues. Pkinase lost up to 58 residues per domain, and every archived stored input was shorter than the original domain. The archive cannot answer whether SA scores higher than intact Pkinase domains.

## How large a change would erase the difference?

Keep every SA prediction and every unchanged control fixed. For each family, multiply the SA mean by the number of stored rows, subtract the sum of unchanged control scores, then divide by the number of missing intact scores. This gives the mean the missing scores would need for the two sets to tie. An aligned residue contributes at most one unit before normalization. Each missing TM-score is therefore bounded by the shorter length divided by the normalization length. Apply the bound separately to each reference repeat, allow for rounding to five decimals, then average over repeats and missing rows.

- **WW and Defensin_beta.** Each family has only one shortened control. Even the largest possible replacement score leaves a positive difference for both predictors under both normalizations. For reference-normalized ESMFold the remaining margins are at least 0.0225 and 0.0030, respectively.
- **SH3.** The 20 shortened inputs averaged 0.8402 with ESMFold. Their intact versions need only average 0.8516 to erase the reference-normalized difference. When using predicted length, the original difference already favors the stored group.
- **PDZ and Pkinase.** The 36 missing intact PDZ scores need to average 0.9211 with ESMFold, up from 0.7931 for their shortened versions. For the 37 Pkinase rows the corresponding values are 0.9197 and 0.8810. Both ties are possible on length grounds alone.

The [bounds for all 32 comparisons](replacement_bounds.csv) are conditional on holding the rest of the archive fixed. They do not establish statistical significance, the likely size of a correction, or the result after rerunning every input on another predictor implementation. The [local pilot](README.md) tests the paired procedure on individual examples.

## Which domains were available?

The [row inventory](seeds.csv) traces all 919 seed intervals to the stored alignment by name, position and sequence hash. The [filter replay](filtering.csv) removed columns with more than 50% gaps. Every row then passed the 30% gap limit. Both predictors used the same first 50 stored rows per family, or all rows in smaller families. One Kunitz entry outside that subset contains an ambiguous residue. The archive includes ESMFold matches for another 80 intact rows outside the common subset. Adding them only to ESMFold would change the comparison between predictors.

All 919 seed rows entered training. “Intact” here means the complete ungapped Pfam interval. It says nothing about independence from training or the presence of the rest of the native protein. See the [split check](holdout.md) for a prospective test.

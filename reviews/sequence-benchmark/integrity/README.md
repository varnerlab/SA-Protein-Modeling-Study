# Which data can we use?

**PNASNEXUS-2026-01356 · Integrity review · 22 December 2026**

**The [intact data and refits](../intact/README.md) address the losses documented here.** This audit covers the original benchmark on retained columns. We found no unexplained changes to the checked source records or score tables. The column filter removed real residues, sometimes many of them. The [historical structural predictions](../../evidence-audit/controls/natural.md) still reflect their original inputs.

## How much was removed?

Across the 120 primary families, each of 6,462 rows served as a test row once. We chose columns using only the training rows in that split. Removing columns with more than 50% gaps in training removed 43,487 of 875,599 test residues (5.0%). Of the 3,748 affected rows, the median loss was six residues. In 145 rows, the loss exceeded 20%. The largest loss was 226 of 392 residues. We found the full interval in the seed file in each case.

Eleven primary rows across seven families contained X or U, outside the benchmark's 20 labels. The full archive corroborated those symbols. The scoring code treats them as unobserved. Nine of the eleven rows also lost residues to filtering. This explains why 3,750 rows had fewer scorable positions than their original length, while 3,748 were shortened. The [row ledger](held.csv) separates the two counts. A further distinction matters for coverage. Even a test row that loses no residues can have gaps in the retained columns. Sixty-nine primary rows had too few observed columns to pass the 80% overlap rule with any partner.

The [training ledger](training_rows.csv) counts a row each time it entered a training split. Of 25,848 primary training occurrences, 57 were excluded and 14,706 of the remaining 25,791 lost residues. The [fold summary](training.csv) records twelve duplicate occurrences within training, all present before projection. Across all 675 splits, no projected test row was identical to a retained training row.

The original grouping used overlap relative to both intact intervals. After projection, 160 primary test rows reached at least 80% identity to a training row at qualifying overlap, including two above 90%. Removing all 160 left the main diversity comparisons close to their original values. In the 15-family supplement, 393 of 557 test rows lost residues and 21 reached the 80% training threshold.

## Does filtering change the conclusions?

These [sensitivity checks](scope.md) reuse the fitted outputs. Each “SA minus” column gives the median extra diversity error of stochastic attention (SA) relative to that control, in percentage points. Positive values favor the control. The last column counts families in which Potts had lower error. The complete-row comparison requires every residue in the original held-out interval to remain scorable. The training data stay fixed.

| Test population | Families | SA minus consensus with noise | SA minus tree | SA minus Potts | Lower error for Potts |
|---|---:|---:|---:|---:|---:|
| Original analysis | 120 | +12.22 | +26.70 | +23.73 | 97 |
| Remove close training matches after projection | 120 | +11.97 | +26.74 | +23.73 | 97 |
| Require at least 95% retention and both exclusions | 106 | +12.52 | +22.48 | +15.20 | 82 |
| Complete test rows only | 74 | +11.31 | +17.87 | +4.67 | 45 |
| No losses in training or test, all folds | 8 | +8.45 | +15.35 | −7.03 | 2 |

The combined check excludes the seven families with X or U and the close test matches described above. Every row restriction preserves the original minimum of ten test pairs across three usable folds. The [summary](sensitivity.csv) and [family records](family_sensitivity.csv) also show both directions of nearest identity and the number of rows contributing to each comparison.

**The Potts result is sensitive to which rows are scored.** On the same 74 families, the median Potts advantage was 15.78 points using their original test rows and 4.67 using only complete rows. The complete analysis covered 2,546 test rows. It changed both the number of pairs and which examples contributed. It cannot identify the effect of filtering alone. In those 74 families, consensus with noise still had lower diversity error than SA in all 74, and SA still had higher average identity to its nearest held-out domain in all 74.

After inspecting the losses, I checked two more subsets. In the eight families with no losses on either side, SA had lower diversity error than Potts in six. All eight were short-domain families. A separate check retained the 55 primary families in which every original interval was corroborated by the full archive and every label was standard. Potts had lower error in 38. Neither subset represents the original balanced cohort.

## What was verified?

- **Source records.** All 7,019 seed intervals matched their identifiers, recorded coordinate lengths, alignment hashes and category encodings. The [cross-check](full.csv) read the separate local Pfam full archive to its end. At identical accession versions and residue coordinates, all 949,131 comparable positions out of 971,119 agreed. Of the intervals, 6,594 had complete corroboration, 223 had partial coverage and 202 had none. Both archives originate from Pfam. The public release server was unreachable during this check, so the local files were not independently authenticated against the distributor.
- **Results.** The saved counts reproduced across the two runs. I reconstructed 24 benchmark score and diagnostic tables from counts and verified byte equality. This includes the primary, tree, profile and Potts comparisons. The [read-only check](../../../code/analysis/sequence_benchmark/integrity_check.py) also verified 3,617 unique historical input files against the existing manifests and read 8,119 records from 56 historical FASTA files. It rejected all 4,141 shortened test views across both panels when checked as intact intervals.
- **Historical exceptions.** Of 919 stored natural rows, 242 were shortened. Of the 376 used as paired structural controls, 162 were shortened, including all 37 Pkinase controls. WEE1 still has 243 residues in the filtered file and 271 in the source interval. The [corrected figures](../../evidence-audit/structure/README.md) repair scoring and pairing. They cannot restore deleted residues. Six archived MSA Transformer files reuse headers. The [archive audit](../../evidence-audit/README.md) preserves records by file order and scores unpadded compositions. The exact source of the submitted Defensin_beta Transformer value remains unresolved. These historical outputs did not supply the new benchmark inputs.

## Before reusing the data

Keep the original analysis and these restrictions together. Use the original interval and its ungapped hash for any claim that a natural control is intact. Keep the 120-family results scoped to shared alignment positions. The checks do not validate function or correct the submitted figures in place.

Run `python -B code/analysis/sequence_benchmark/integrity_check.py` from the repository root to check the frozen [tables and protocols](checksums.csv), raw seed intervals and archived inputs without refitting. The command checks for changes since this audit. It does not intercept other scripts. To repeat the detailed checks with the original [scratch inputs and counts](../potts/audit.md), use the following commands. The full archive pass reads about 19 GB of compressed data.

```sh
driver=code/analysis/sequence_benchmark
python -B "$driver/integrity_full.py" reviews/sequence-benchmark/integrity/full.csv
python -B "$driver/integrity.py" "$work"
python -B "$driver/integrity_sensitivity.py" "$work"
python -B "$driver/integrity_tables.py" "$work"
python -B "$driver/integrity_check.py"
```

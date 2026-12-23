# Archived structure comparison, version 1

**22 December 2026.** This retrospective analysis uses the [verified historical pairs](../data/historical_observations.csv). Old aggregate scores and a few example crops in the [earlier review](../../codex-rebuild-plan-review-2.md) were already known. The choices below precede the new ensemble scores.

## Reference decisions

Use the [reviewed boundaries](references_v1.csv) and the [source snapshots](sources/urls.csv). Match the PDB author chain, the mmCIF label chain and the accession independently. Use only observed polymer residues with a Cα atom, with no imputation. Retain phosphothreonine 197 in 1ATP at its observed coordinates under the parent threonine label. As a sensitivity check, also omit it. Exclude water and ligands.

Use all PDBe Pfam repeats and average their metrics equally within each prediction. Retain individual repeats for inspection. The HuD protein in 1FXL has two RNA recognition motifs. It is chain A in author numbering and B in mmCIF. Score all three fingers in 1ZAA. Use the deposited representative model 1 of 1E4S and check sensitivity across the 20 models. For 1PIN the PDBe mapping lacks PF00397. Use the InterPro Pfam assignment on Q13526 (7–37), with CATH (6–37) and observed UniProt (6–39) as alternatives. Do not choose a boundary or model by its score.

## Sampling and inference

The primary comparison is the ESMFold mean difference between stochastic attention (SA) generation and the archived, alignment-filtered stored set. Treat the stored set as a fixed benchmark. The first 50 generated observations represent ten chains with five observations each. Use their ten means as the sampling units. For each family, subtract the stored mean from each chain mean and enumerate all 1,024 sign assignments. Use the two-sided absolute mean statistic. This conditional test assumes independent, symmetric chain deviations under the null. The shared training alignment and starts sampled without replacement limit that assumption. Interpret the tests as exploratory.

Adjust the eight primary reference-domain TM-score tests together by Benjamini–Hochberg at 5%. Use separate eight-test groups for AlphaFold2 TM-score and each predictor's confidence. Treat AlphaFold2 as a paired comparison on the same inputs. Summarize agreement within family and method, including paired differences and rank correlation. For sensitivity, also give 95% percentile intervals from 10,000 resamples of whole SA chains and stored rows separately. These intervals treat the stored rows as exchangeable and cannot capture uncertainty across families or related homologs. Do not test retrieval or bootstrap controls as independent replications.

## Scores and displays

Rerun the archived TM-align executable with prediction first and cropped reference second. The primary TM-score uses the observed reference-domain length. Retain query-normalized and historical whole-chain scores, aligned residue count, both coverage fractions and Cα root mean square deviation (RMSD). Use Cα mean predicted local distance difference test score (pLDDT) as confidence, keeping the historical all-atom measure. Report strict thresholds above 0.5 and 70 descriptively. A threshold crossing alone does not establish a fold.

Display full per-observation distributions with actual counts. Recover Figure 5's selection using the highest mean archived AlphaFold2 confidence from the score JSON, breaking ties by lowest original index. Show those examples in the ensemble distributions. Use the TM-align transform for the full observed reference domain and prediction, retaining unaligned regions. Show every repeat separately for repeated domains. No displayed value may come from the old hard-coded captions. No new structures are predicted.

**Inventory amendment before rescoring.** PDZ has 50 coordinate files but only one score JSON. Reconstruct the old selection among available JSON files and label it as such. Select the revised gallery uniformly by highest mean Cα pLDDT among all 50 AlphaFold2 coordinate files per family, breaking ties by lowest original index. Report both selections and flag any disagreement.

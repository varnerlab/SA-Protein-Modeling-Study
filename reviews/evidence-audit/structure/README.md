# Figures 4 and 5 measure different aspects of structural agreement

**Phase 2 · PNASNEXUS-2026-01356 · 22 December 2026 · Internal review**

**Keep the structural comparison and narrow its interpretation.** On the eight archived families, both ESMFold and AlphaFold2 gave stochastic attention (SA) outputs higher mean TM-scores than the alignment-filtered stored sequences when scored against the observed reference domain. The size and sometimes the direction of the difference depend on length normalization. These predictions support a claim of structural similarity to the reference. They cannot establish better folding than intact natural proteins, experimental function or an advantage over consensus with noise.

[Figure 4 shows the full distributions](figure4.png) and [Figure 5 shows the selected overlays](figure5.png). These are review copies. The submission files and original predictions are unchanged.

## Why the original figures appeared inconsistent

Figure 4 averaged ESMFold scores normalized by the length of a whole reference chain. A short domain can align closely to one part of that chain while covering little of it. Figure 5 selected the highest-confidence AlphaFold2 prediction in each family. Its PyMOL alignment iteratively removed outlying atom pairs, and the rendering removed unaligned reference regions. A small root mean square deviation (RMSD) among the remaining atoms says little about the fraction of a chain covered.

**WW isolates the reference effect.** For the very same AlphaFold2 example, the whole-chain TM-score was 0.184 against a 153-residue chain. A fresh fit against the 31-residue WW domain scored 0.665 with 30 aligned residues and Cα RMSD of 1.24 Å. Across all 50 SA examples the ESMFold mean moved from 0.181 to 0.653. The revised figures use the same domain and scoring program throughout.

I [reproduced all eight printed labels](legacy_gallery.csv) to their published precision. The old PDZ alignment, for example, retained 329 of 422 atom pairs after five refinement cycles and yielded 0.35 Å. The domain fit gives 1.14 Å over 79 aligned Cα pairs. The difference reflects both the fitting procedure and the atoms compared. Even the original labels gave Pkinase and Defensin_beta RMSDs above 1 Å. **Remove the blanket sub-angstrom claim.** In the revised gallery four of eight family values are below 1 Å after averaging repeats, and six of eleven individual overlays are below 1 Å.

The [selection check](selection.csv) found only one archived confidence JSON for PDZ. Ranking all 50 coordinate files by mean Cα confidence chose the same PDZ example and reproduced the other seven selections. The [gallery table](gallery.csv) links each selected prediction to the ESMFold prediction for that sequence. Each example illustrates the high-confidence end of the AlphaFold2 distribution.

## What survives rescoring

The primary score uses the observed reference domain as the normalization length. Differences are SA generation minus stored means, computed before rounding. Each predictor has 50 generated predictions per family. The stored column gives the number of available controls per predictor.

| Family | Stored n | ESMFold SA | ESMFold stored | Difference | Adjusted q | AlphaFold2 difference |
|---|---:|---:|---:|---:|---:|---:|
| RRM | 50 | 0.8833 | 0.8089 | +0.0744 | 0.0026 | +0.0729 |
| SH3 | 50 | 0.8623 | 0.8578 | +0.0045 | 0.4102 | +0.0216 |
| WW | 50 | 0.6529 | 0.6224 | +0.0305 | 0.0026 | +0.0637 |
| Kunitz | 50 | 0.9182 | 0.8960 | +0.0223 | 0.0026 | +0.0231 |
| zf-C2H2 | 50 | 0.6710 | 0.6372 | +0.0338 | 0.0156 | +0.0350 |
| PDZ | 44 | 0.9043 | 0.7996 | +0.1047 | 0.0026 | +0.1276 |
| Pkinase | 37 | 0.9197 | 0.8810 | +0.0387 | 0.0026 | +0.0447 |
| Defensin_beta | 45 | 0.6013 | 0.5892 | +0.0121 | 0.0026 | +0.0328 |

The [conditional comparisons](contrasts.csv) use ten five-output SA chains, with the stored mean held fixed. Seven ESMFold contrasts and eight AlphaFold2 contrasts had Benjamini–Hochberg adjusted q below 0.05 in separate groups of eight. This is a retrospective comparison with a specific set of training examples. The sign-flip test on chain means assumes symmetric, independent deviations under the null. Starts sampled without replacement and shared training data limit that assumption. The [protocol](protocol.md) specifies a separate bootstrap sensitivity analysis that also resamples stored rows. The latter puts the lower limit near zero for ESMFold zf-C2H2 and Defensin_beta.

**Keep length sensitivity next to the primary estimates.** Using predicted length instead of observed reference length changes the ESMFold difference from +0.0045 to −0.0122 for SH3 and from +0.0387 to −0.0067 for Pkinase. The AlphaFold2 Pkinase difference falls from +0.0447 to +0.0001. No stored Pkinase sequence has the generated length of 262 residues. The 37 archived controls average 248.4 residues. In a [post hoc exact-length comparison](length_sensitivity.csv), six other families still favor SA with ESMFold, but PDZ has only six equal-length controls. Matching lengths cannot restore residues lost during alignment filtering.

**Replace the pooled predictor correlation.** Across the [776 paired inputs](predictor_pairs.csv), the within-family Spearman correlation of domain TM-scores for SA ranges from 0.54 to 0.80, with median 0.68. For stored sequences the range is 0.15–0.93, with median 0.74. The two predictors agree on the direction of the primary means while ranking individual examples differently. The [agreement table](agreement.csv) gives the paired gaps and correlations. These statistics answer a different question from the prior correlation across pooled group means.

Use mean Cα confidence (pLDDT) consistently. The [distribution table](distributions.csv) includes the all-atom convention for comparison. With ESMFold, 39 of 50 SH3 generation outputs exceed 70 on the Cα measure. After adjustment, mean confidence differed at q below 0.05 for SH3 (lower for SA) and Kunitz (higher for SA). A nonsignificant contrast in other families cannot establish equal confidence. Treat TM-score above 0.5 as a descriptive threshold, particularly for short domains.

## Reference and reproducibility record

The [manifest](manifest_v1.csv) records author and mmCIF chain identifiers, residue numbers, coordinate revisions, repeats, conformers and hashes. The [source inventory](sources_v1.csv) preserves the eight RCSB PDB coordinate files and annotation snapshots with URLs and hashes. PDBe mapping responses carry no release identifier, so the inventory uses the retrieval date and exact content hashes. The [InterPro release record](sources/interpro-release.json) lists InterPro 111.0 and Pfam 39.0. Those versions describe the InterPro snapshot.

- Correct Table S4 to [HuD for 1FXL](https://www.rcsb.org/structure/1FXL). Use both [RNA recognition motifs](https://www.ebi.ac.uk/pdbe/api/mappings/pfam/1fxl) and all three [1ZAA zinc fingers](https://www.ebi.ac.uk/pdbe/api/mappings/pfam/1zaa). Average scores within each observation. Keep both repeats or all three fingers visible in the gallery.
- The [PDBe entry for 1PIN](https://www.ebi.ac.uk/pdbe/api/mappings/pfam/1pin) omits the WW assignment. Use the [InterPro Pfam interval on Q13526](https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/Q13526/) at 7–37. The ESMFold difference remained positive under [CATH](https://www.ebi.ac.uk/pdbe/api/mappings/cath/1pin) and [UniProt](https://www.uniprot.org/uniprotkb/Q13526/entry) alternatives, ranging from +0.0261 to +0.0305 across all three definitions.
- Use representative model 1 of [1E4S](https://www.rcsb.org/structure/1E4S). The difference remained positive across all 20 conformers for each predictor. The manifest records the accession in the deposited mmCIF file. The [accession cross-check](accessions.csv) found one difference. For 1E4S the file lists Q09753 and RCSB currently links P60022. Both refer here to the same deposited coordinates.
- Restore phosphothreonine at position 197 in chain E of [1ATP](https://www.rcsb.org/structure/1ATP) with its parent threonine label. Omitting it altered each contrast by less than 0.001. The Kunitz reference uses alternate location A for ambiguous side chains. Its Cα coordinates are unambiguous. See the [individual sensitivity results](reference_sensitivity.csv).

The [observation table](observations.csv) retains all 1,576 ESMFold and 776 AlphaFold2 predictions. The [domain table](domain_scores.csv) contains 9,636 comparisons including alternative references. The replay used 8,200 distinct alignments after reusing identical coordinate files. A second run reproduced the 50 existing tabular and domain files byte for byte. Independent checks verified the aggregation, input pairing, historical labels and 32 adjusted tests.

From the repository root, run these [scripts](../../../code/analysis/structure_audit/) in order with the archived TM-align executable, Python 3.12, Biopython 1.85, NumPy 1.26, SciPy 1.13, Matplotlib 3.9 and PyMOL 3.1. The inputs are local. No new folding is involved.

```sh
python -B code/analysis/structure_audit/references.py
python -B code/analysis/structure_audit/score.py
python -B code/analysis/structure_audit/summarize.py
python -B code/analysis/structure_audit/plot.py
python -B code/analysis/structure_audit/gallery.py
python -B code/analysis/structure_audit/verify.py
```

## Next decision

Retain the corrected comparison as evidence about these predictions. The next controls for a stronger interpretation are intact, held-out natural domains and consensus with noise evaluated under the same predictor and scoring conventions. Neither is in this archive. The present results do not resolve predictor preference for family-typical sequences. Keep broad expansion contingent on the [revision priorities](../../revision-priorities.md).

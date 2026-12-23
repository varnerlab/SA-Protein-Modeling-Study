# Priorities for the Nexus revision

**22 December 2026 · PNASNEXUS-2026-01356**

**Status on 23 December.** The proposed 292-prediction pilot has not run. The dates and computing estimates below are planning assumptions. [Start here for the evidence we can use now](start-here.md).

**Keep the submitted alignment filter and decoder. Move next to the structural controls.** In the [length check](sequence-benchmark/length-check/README.md), stochastic attention (SA) produced one residue per retained column in all 600 filtered fits. All 90,000 outputs fell within their family's observed range. The 400 SA inputs used for the original structure predictions were each within two residues of their family's median length.

**Keep the three sequence comparisons distinct.** The [original protocol](sequence-benchmark/protocol.md) scored shared positions on retained columns. Filtering shortened 3,748 of 6,462 test rows. The [follow-up scoring](sequence-benchmark/intact/README.md) counted every position occupied by either member of a pair and used 6,451 complete eligible test domains. It evaluated both the earlier outputs and a refit that expanded training rows and columns.

| Analysis | Families where SA had higher mean identity to the nearest held-out domain | Families where consensus with noise matched diversity better |
|---|---:|---:|
| [Original filtered fits, retained positions](sequence-benchmark/README.md) | 116/120 | 120/120 |
| [Same fits, complete test domains](sequence-benchmark/length-check/README.md) | 115/120 | 120/120 |
| [Expanded refit, complete test domains](sequence-benchmark/intact/README.md) | 113/120 | 120/120 |

Use the middle row to explain how the submitted approach compares on complete domains. Its two conclusions persist after excluding all seven families with nonstandard residues, with counts of 108/113 and 113/113. Preserve the original analysis and identify the later checks as follow-ups. Neither reviewer required SA to outperform consensus on every measure.

**Treat the expanded refit as a sensitivity analysis.** In that setting, 70,987 of 90,000 SA outputs exceeded the family maximum. The [99.96% figure](sequence-benchmark/followup/README.md) measures how often reconstruction filled gaps in resampled training rows from the expanded alignment. This finding describes the effect of reconstructing across many sparsely occupied columns. It gives no measure of folding success.

## What this paper can add

The [earlier SA paper](https://arxiv.org/pdf/2603.06875v3) already presents the closed-form score, the entropy criterion, the square-root argument for random patterns and an RRM example. The new question is how faithfully SA represents variation across real protein families, especially when few examples are available. Treat the fitted temperature relationship as an empirical observation. In the [eight-family check](evidence-audit/data/scaling.csv), log family size predicted the critical inverse temperature about as well as the square root of the number of principal components.

**Use PDZ as an illustration.** In the historical run, SA passed the composition and nearest-neighbor checks. Its median pairwise identity was 44.6%, compared with 20.3% among stored sequences. The distinction between proximity and diversity is visible in the [scores](evidence-audit/consensus/measures.csv) and [identity distributions](evidence-audit/consensus/percentiles.csv). Use the new families for the broader test. Restrict claims to small curated seed alignments. None of the 120 primary families had a full alignment with 50 or fewer entries.

## Order of work

Use **February 1, 2027** for planning, assuming the [extension request](extension-request-short.txt) is granted. The [decision letter](<PNASNEXUS-2026-01356 - Decision and Reviewer Reports - 2026-11-02.pdf>) gives January 1. Editorial confirmation is pending.

1. **By December 29, check structural feasibility with a pilot.** The [reference review](sequence-benchmark/structure-inventory/review/README.md) covers all 77 candidates within the working length range. I recommend 46 main families and 12 sensitivity families. Keep all 120 in the sequence comparison and explain the shortfall in experimental reference coverage to Reviewer 1. The [proposed pilot](sequence-benchmark/structure-inventory/review/comparison.md) includes four scored families and one missing-reference check. Its 292 calls are estimated to take about four hours.

   For Reviewer 1, items 5 and 8, and Reviewer 2, item 6, keep all eligible intact held-out controls in the main comparison. Within the proposed 46 families, 43 had an exact length match in at least one split and 23 in all five. Requiring matches in every split would leave only one family with a median above 160 residues. Use exact length matching as a secondary check.

   Compare SA, consensus with noise and intact held-out domains on the same predictor implementation. The [120-family archive](sequence-benchmark/reference-2026-12-22/README.md) preserves anonymous counts, so a structural comparison requires separately verified inputs and new predictions. The [estimated main workload](sequence-benchmark/structure-inventory/review/budget.csv) takes 223–246 serial hours at two observations per SA chain or 122–135 at one. Reassess these estimates before committing to a larger run.

   Address the editor and Reviewer 1, item 9, separately. The [PDZ and SH3 assays](evidence-audit/README.md) measured single substitutions in reference proteins. Restrict the structural claim to predicted similarity to known domains. Folding and function of complete SA outputs remain experimentally untested.
2. **By January 8, resolve the remaining sequence claims.** Show the [sampling limits](sequence-benchmark/audit.md), report the 15 supplementary families separately and remove the exclusivity claim. Include [Potts](sequence-benchmark/potts/README.md) in the revised abstract and main comparison for Reviewer 2. Potts had lower diversity error than SA in 97 families on retained columns, 98 when rescoring those fits on complete test domains and 93 after the expanded refit. In the expanded refit, 72.8% of Potts outputs and 0.7% of SA outputs exceeded 90% identity to training examples. The median Potts-to-SA time ratio was 21.9 across [six expanded fits](sequence-benchmark/followup/speed.csv). The [filtered panel](sequence-benchmark/potts/speed.csv) gave 16.4 on a different set of cases.

   Show both search directions. For the filtered fits scored on complete domains, the [median SA advantage over the tree](sequence-benchmark/length-check/differences.csv) was 8.49 identity points starting from outputs and 0.65 starting from natural domains. After the expanded refit, these differences were +0.29 and −7.01 points. The [matching analysis](sequence-benchmark/followup/matched.csv) on expanded fits retained all 120 primary families against consensus and only four against Potts. Keep matched and full-cohort results separate.

   **Drop the physical coupling claim.** After average product correction the median paired correlation difference was +0.0047 against shuffled training fits and −0.0197 against the empirical profile model. Give the [control comparisons](sequence-benchmark/followup/association_summary.csv) alongside the [natural reference](sequence-benchmark/intact/reference_summary.csv). Describe the limits of pretrained model coverage.
3. **By January 15, finish the structural interpretation.** Pair the [corrected figures](evidence-audit/structure/README.md) with the [intact and equal-length comparisons](evidence-audit/controls/natural.md). Of 376 historical training controls, 162 lost residues. For RRM the mean ESMFold TM-score difference fell from +0.0744 against all 50 controls to +0.0009 against ten intact controls of equal length. The subsets differ in membership, so the change cannot be attributed to length alone. Report structural coverage separately from sequence coverage.
4. **By January 25, assemble the revision.** Use the [reviewer checklist](codex-rebuild-plan-review-3.md) to link each reply to evidence and revised pages. Reserve the remaining week for coauthor review, reproducibility checks, a synchronized plain-text abstract and the final submission files.

## When to decide

The new sequence evidence gives the paper a distinct empirical question. The main remaining risks are the editor’s request for experimental validation and the breadth of the structural comparisons. Reassess those gaps against the confirmed window before committing to a larger folding campaign.

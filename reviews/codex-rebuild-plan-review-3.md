# What the PNAS Nexus revision still needs

**PNASNEXUS-2026-01356 · 22 December 2026 · Internal review of [plan v3](rebuild-plan-v3.md)**

Keep v3 as the structural work plan and begin with the archive checks. Before expanding the benchmark, decide what the paper will claim, which families and methods will test it, and how the comparisons will be scored. The editor singled out novelty and experimental validation. Even a successful rebuild leaves both questions open.

## The decisions to make first

1. **Define the contribution.** The Introduction credits the earlier stochastic attention (SA) paper with introducing the method. The strongest new question is how well SA represents naturally small families, where it fails, and what it costs relative to simpler alternatives. Drop “only tested method” throughout. In Tables S14 and S16, SA and consensus with noise each meet two criteria in six of eight families. Composition divergence falls below 0.05 and mean nearest-neighbor identity falls inside the natural range. The [Table S16 script](../code/baselines/run_consensus_baseline.jl) scores novelty before decoding for the control and after decoding for SA. A tie on all three criteria remains unverified.
2. **Set the scope of validation.** Reviewer 1 explicitly allows substantially narrower claims in place of new experiments. I recommend that route. Distinguish predicted structures, published single-mutant measurements and unmeasured function of complete generated sequences. Remove the inference about structure-predictor bias from substitution tolerance (Discussion, lines 288–294).
3. **Specify the benchmark before the pilot.** Define the broad sequence comparison and the structural comparison separately. Aim for more than 100 naturally small families with a documented selection rule. Keep families without a usable structure in the sequence analysis. If resources restrict structural coverage, select that subset before seeing outcomes, report every exclusion, and acknowledge the portion of Reviewer 1's request that remains unmet. Define routes B and C in terms of families, methods, predictors and missing results. V3 names both routes without defining either.
4. **Separate historical replay from evaluation.** The archived SA results used the full cleaned seed alignments. A sequence used to build the model cannot serve as its held-out control. Specify the holdout before any data-dependent cleaning, representation fitting, consensus estimation or baseline fitting. Track raw seed depth, cleaned depth and training depth separately. Distinguish an intact training sequence from an intact held-out positive control.

The [decision letter](<PNASNEXUS-2026-01356 - Decision and Reviewer Reports - 2026-11-02.pdf>) sets **January 1, 2027**. The [extension draft](extension-request-email.txt) requests February 1. I found no confirmation of an extension. Confirm the deadline now and avoid promising a complete expansion until the workload is known.

## Findings from the archived data

These checks use the [submitted paper](main-2.pdf), [supporting information](si-appendix.pdf) and local files under `code/`. They are sensitivity checks on the existing eight families. No new sequences or structures were generated.

### Figure 3 needs a new comparison

I recalculated the Kullback–Leibler (KL) divergence of the stored amino acid frequencies from the generated frequencies, pooling residues within each set. I kept the reference, alphabet and smoothing in [Protein.jl](../code/src/Protein.jl), lines 316–335, fixed. I changed only whether the evaluator padded or truncated the saved outputs. Lower KL means closer overall composition.

| Pkinase method | Sequences padded out of 150 | Median residues added among padded sequences | Historical KL | KL at saved length |
|---|---:|---:|---:|---:|
| SA | 0 | — | 0.0350 | 0.0350 |
| EvoDiff | 99 | 101 | 0.1734 | 0.0133 |
| MSA Transformer | 149 | 24 | 0.0519 | 0.0084 |

Both baselines move from higher KL than SA to lower KL. Overall composition cannot establish positional agreement. The archived EvoDiff and MSA Transformer outputs omit internal gaps, so positional comparisons need a documented alignment and coverage rule. Report padding and truncation by method and family, including the profile hidden Markov model (HMM).

Using the full saved files, I reproduced 23 of the 24 historical KL values for the three Figure 3 baselines. The [remaining row](../code/baselines/results/baseline_comparison.csv) for Defensin_beta and MSA Transformer matches the first 111 records of the saved file, including the reported standard error (0.03832 ± 0.05246). All 150 give 0.03528 ± 0.02930 under the historical calculation. Table S2 says 150. Check which snapshot supplied each result before replacing the table. The match does not explain why the counts differ.

### Identity and diversity need separate tests

The [identity function](../code/src/Protein.jl), lines 277–287, skips hyphens. All eight stored alignments use dots for gaps. Dot pairs can count as matches, and a residue opposite a dot counts as a mismatch. Section S20 says gaps were excluded. Restricting comparisons to columns with standard residues in both sequences gives one of 1,200 generated sequences above 90% identity to a stored sequence. The submitted count was zero. Use one documented gap rule for substitution counts and identity ranges. The separate effective family size calculation already skips dots.

A family mean inside the natural range can conceal many individual values outside it. Even under the original rule, 39 of 150 generated zf-C2H2 sequences exceed the highest nearest-neighbor identity among the stored sequences. For Pkinase, 144 of 150 exceed it. Tables S13 and S14 also report higher mean pairwise identity within the generated set than within the stored set in all eight families. Distinct outputs alone do not establish comparable diversity.

### The link to experimental data needs an audit

Section S11 says the seed alignment contains the reference protein used in each deep mutational scanning assay. The [analysis](../code/dms-validation/analyze_dms.py), lines 83–131 and 172–224, uses chicken GRB2 to map a human SH3 assay by residue number. Under this mapping, the reference amino acid differs at 3 of 45 assay-covered positions, affecting 212 of 2,396 matched events. I found no such differences at the 79 mapped PDZ positions. Verify the correspondence and report sensitivity to excluding ambiguous matches. A species difference alone does not establish a numbering error.

I reproduced the event totals in Table S8. The 4,313 PDZ events reuse 415 distinct assay entries and the 2,396 SH3 events reuse 227, counting each position and substituted residue once per assay. Report both counts and distinguish the frequency of a substitution in generated sequences from the number of independent experimental measurements. Reassess uncertainty accounting for reuse of the same measurement and for shared sampling chains.

### The statistical fixes extend beyond structures

- **Figure 3A.** The [analysis](../code/baselines/analyze_baselines_stats.jl), lines 102–143, 227–233 and 318–326, plots KL pooled over 150 sequences. It tests KL from groups of five and assigns stars from raw p-values. For RRM, the plotted SA value is 0.060 and the [mean across the tested blocks](../code/baselines/results/baseline_statistical_tests.csv) is 0.343. Use uncertainty and comparisons for the plotted quantity. Respect actual sampling units and state which tests share a multiplicity correction.
- **Bootstrap controls.** The [Figure 1 script](../code/pfam-families/regenerate_figures.jl) resamples stored vectors from principal component analysis (PCA) and decodes them. The [structural control](../code/structure-validation/run_structure_validation.jl) resamples stored sequences directly. Name them separately. The first includes reconstruction error, so its divergence cannot be attributed to resampling alone.
- **Covariation.** The [Table S17 analysis](../code/baselines/run_permuted_alignment.jl) compares both the real and permuted conditions with the original alignment. It estimates each marginal frequency using rows with valid residues at both positions. The [Table S6 analysis](../code/covariation/run_covariation_analysis.jl) uses every valid residue in each column. For WW, the reported mutual information correlations for the original SA run are 0.73 and 0.71, respectively. Unify the gap convention before comparing corrected results with the permutation control.
- **Protocol.** V3 flags two families affected by the discrepancy between the code, which rounds the generation inverse temperature, and the manuscript, which takes the ceiling. The [archived family summary](../code/pfam-families/data/pfam_family_summary.csv) shows four, including PDZ and Defensin_beta as well as Pkinase and zf-C2H2. Reconcile both copies of Algorithm 1 with the archived run. The effective sample size in Table S11 describes energy trajectories. It cannot serve as the sample size for the 150 decoded sequences.

## Coverage of the reviewer reports

“Covered” means v3 specifies the main work. “Partial” means a decision or deliverable is missing. “Open” means the response needs a separate task. These labels assess the plan. The work itself remains to be verified.

### Reviewer 1

| Item | V3 | What the response should show |
|---|---|---|
| 1 | Open | Identify what the earlier SA paper established. State the new empirical question and narrow the claims about function and generality. |
| 2 | Partial | Show the distribution of sequence counts per Pfam seed alignment and original selection rationale. Include naturally small seeds of about 20–50 sequences, sparse annotations, disorder, transmembrane regions and frequent insertions or deletions. Report every attempt and failure. |
| 3 | Partial | Specify the requested benchmark of more than 100 families and substantial coverage above 80 residues. Distinguish domains from full proteins and alignment columns from actual length. |
| 4 | Covered | Explain why Figure 4's ESMFold ensemble and Figure 5's selected AlphaFold2 examples differ. Show TM-score, aligned length, coverage and root-mean-square deviation for the same predictions and reference domains. Correct the sub-angstrom claim. |
| 5 | Partial | Show per-sequence violin or swarm plots on common axes by family for all methods and controls, including held-out natural sequences. Give medians, quartiles, extremes, fractions above TM-score 0.5 and prediction confidence (pLDDT) 70, actual denominators and uncertainty accounting for chains. |
| 6 | Partial | Compare generated and natural pairwise identity distributions, identity to held-out sequences, per-position divergence or profile likelihood, and coverage of natural sequence clusters. |
| 7 | Open | Make Pkinase a central failure case. Discuss its low covariation and high similarity to stored sequences together with the corrected composition comparison. |
| 8 | Open | Report how structure scores and the availability of usable references vary with depth, alignment quality and length. Separate naturally shallow families from subsampled ones. |
| 9 | Open | Address predicted versus measured fitness directly. If retaining a prediction claim, compare predictions with held-out measurements for the same assayed variants and include a simple frequency comparator. Otherwise explain the limit of the substitution analysis. |
| 10 | Open | Replace the padded Figure 3 comparison and document how homologous positions are identified. |
| 11 | Open | Define the natural homolog collection and its coverage. Address the requested UMAP visualization, identity plots and trees. Explain any omissions. A projection alone cannot establish novelty or ancestry. |

The median cleaned seed count in Table 1 is **61.5**, correcting the reviewer's estimate of about 84. Only three of eight have 20–50 entries. The [Pfam 36.0 census](../code/pfam-census/data/pfam_seed_sizes.csv) contains 4,590 of 20,795 seeds in that inclusive range before filtering. Use a single Pfam release for the new cohort and its comparison population. For example, the census lists 144 entries for PF00096 and the [local seed header](../code/pfam-families/data/PF00096/PF00096_seed.sto) lists 151.

### Reviewer 2

| Item | V3 | What the response should show |
|---|---|---|
| Significance | Open | Explain in plain language why the alignment supplies the score without training a score network. If the scaling claim stays, describe the fitted critical inverse temperature as linear in the square root of PCA dimension. |
| 1 | Open | Include Potts in the abstract and report measured speed and fidelity tradeoffs. Recheck comparative rankings after rescoring. |
| 2 | Partial | Bring consensus with noise, convex mixing and both resampling definitions into the main comparison. Score novelty at the same stage for every method. |
| 3 | Open | Apply the same identity interpretation to Figures 1 and 3 and Tables S1, S2 and S10. Add the 80% and two-substitution checks and distinguish individual observations from family means. |
| 4 | Open | Report how often and by how much each baseline was padded or truncated. State the effect in the main Results. |
| 5 | Open | Apply average product correction (APC) to mutual information. Compare raw and corrected results with repeated within-column shuffles and the profile HMM. If SA does not separate from those controls, withdraw the coupling claim. |
| 6 | Partial | V3 includes consensus with noise. Specify which predictors cover that control and limit the bias analysis to matched comparisons. |
| 7 | Open | Clarify that computing resources constrain individual laboratories. |
| 8 | Open | Use the same symbols for the encoding and memory matrix in both copies of Algorithm 1 and in Section S1. |
| 9 | Partial | Reconcile uncertainty estimates across tables, identify the units tested, and justify the structural sample sizes. Figure 4 says 50 throughout, while the [stored counts](../code/structure-validation/results/structure_validation_results.csv) include 44 for PDZ, 37 for Pkinase and 45 for Defensin_beta. |
| 10 | Open | Report the WW language-model effect size (Cohen's d = 1.03 in Table S7) explicitly and distinguish this score from measured fitness. |
| 11 | Open | Mention that reweighting at 80% identity leaves the effective seed count unchanged for six of eight families in Table 1. |

## When to expand and what to submit

Move the decisions about methods and failure counts ahead of Phase 5. In Phase 2c, define the intact natural controls and reserve the new predictions for the pilot. Use the five-family pilot to check that every planned comparison produces a result or an explicit reason for its absence. Distinguish missing references from failed predictions. A family without a reference can still contribute confidence scores. Test the actual production configuration, define what happens if the backend comparison fails, and budget the entire comparison, including baseline costs. Keep the original eight as a separate historical analysis.

For each reviewer comment, record the response, supporting result and revised page or figure. The editor requests a point-by-point response, a marked manuscript and a cover letter listing changes by file. Plan the clean report around the 12-page limit excluding references, title page and acknowledgments. Include data availability in Methods, public code and data, figure alt text beneath each legend, and no graphical abstract. Prepare a synchronized plain-text `abstract.txt` with the revision package.

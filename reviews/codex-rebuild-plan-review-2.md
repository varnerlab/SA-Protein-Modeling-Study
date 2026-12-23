# Review of revision 2

**I would now approve the rebuild to start. I would withhold approval for the expanded folding campaign.**

The remaining risks are primarily scientific. In particular, I found that the existing natural-sequence control has been altered by alignment cleaning, that the reference-domain annotations are genuinely ambiguous, and that the reported predictor concordance is almost incapable of detecting disagreement about the principal result.

I performed a read-only review, including rerunning the bundled TM-align against all 1,576 archived ESMFold structures and checking the eight reference mappings against public PDBe and InterPro records. I installed nothing, modified no files, wrote no analysis scripts, and ran no folding inference.

Below, `SV/` denotes `code/structure-validation/`.

## 1. Phase ordering — keep Phase 2 ahead of Phase 4

The scoring decision does not require new folding inference. It requires a definition of what constitutes successful recovery of a family domain, independent reference annotations, and existing coordinates.

I would, however, start the one-day backend feasibility investigation alongside Phase 2. There is no reason to serialize those two activities, particularly with a February deadline.

The more important sequencing error is that several items under **Also fix** are prerequisites for Phase 2.

- Resolve AF2 sequence matching before recalculating concordance.
- Resolve reference identity, model selection and domain boundaries before changing normalization.
- Define the sampling unit and multiple-testing family before rechecking significance.
- Freeze the primary scoring rule before inspecting the revised generated-versus-stored results.

New folds become necessary when testing backend equivalence, evaluating new controls, and addressing the natural-sequence problem below.

## 2. Gate A — achievable, and I effectively reproduced it

I would retain the \(10^{-8}\) tolerance proposed in the earlier review.

I independently reconstructed the historical aggregate calculations from the archived coordinates using the bundled TM-align executable.

| Check | Result |
|---|---:|
| Family-method sample counts | 32/32 agree |
| All-atom pLDDT means | 32/32 agree |
| Reference-normalized TM means | 32/32 agree |
| pLDDT and TM second moments underlying the reported SEs | 32/32 agree for both |
| Counts above both reported thresholds | 32/32 agree for both |

The target is `SV/results/structure_validation_results.csv:2–33`. The historical calculations are defined in `SV/run_structure_validation.jl:68–86,130–159,300–335`.

**The pLDDT split does not create ambiguity for Gate A.** All 32 historical rows use all-atom means. The Cα convention belongs to a separate analysis, `code/analysis/consensus_plddt_regression.py:43–52`.

I found one particularly easy way to fail Gate A accidentally.

| WW generated ensemble | Mean TM-score |
|---|---:|
| Historical five-decimal TM-align output | 0.1809488 |
| Compact `-outfmt 2` output, four decimals | 0.1809400 |

That difference exceeds \(10^{-8}\) by a factor of 880. The underlying alignments can be identical.

Specify the historical binary hash, argument order, default output format, original reference bytes, sample-standard-error calculation and strict `>` comparisons. Require exact integer threshold counts.

I found no evidence that alignment nondeterminism is a material obstacle here. I would time-box unexplained discrepancies to half a day and classify them before investigating further. Remove the unlimited instruction to “chase any mismatch.”

For the revised analysis, I would use mean Cα pLDDT as the primary per-residue confidence measure and preserve the historical all-atom calculation as a sensitivity analysis.

## 3. SIFTS plus Pfam is insufficient as currently specified

I queried the current PDBe Pfam mappings for all eight structures. These are the returned author-residue ranges, with the exceptions that need explicit decisions.

| Reference | PDBe Pfam assignment | Remaining problem |
|---|---|---|
| [1FXL A](https://www.ebi.ac.uk/pdbe/api/mappings/pfam/1fxl) | 41–111, 127–195 | Two RRMs. Wrong protein name in Table S4. |
| [1SHG A](https://www.ebi.ac.uk/pdbe/api/mappings/pfam/1shg) | 10–55 | 46 residues against a 48-position alignment. |
| [1PIN A](https://www.ebi.ac.uk/pdbe/api/mappings/pfam/1pin) | **No PF00397 assignment** | Only PF00639, the catalytic domain, is returned. |
| [1BPI A](https://www.ebi.ac.uk/pdbe/api/mappings/pfam/1bpi) | 4–56 | Straightforward under this annotation source. |
| [1ZAA C](https://www.ebi.ac.uk/pdbe/api/mappings/pfam/1zaa) | 5–29, 35–57, 63–85 | Three separate zinc fingers. |
| [1BE9 A](https://www.ebi.ac.uk/pdbe/api/mappings/pfam/1be9) | 313–391 | 79 residues against an 83-position alignment. |
| [1ATP E](https://www.ebi.ac.uk/pdbe/api/mappings/pfam/1atp) | 43–297 | A modified residue disappears from the cached coordinates. |
| [1E4S A](https://www.ebi.ac.uk/pdbe/api/mappings/pfam/1e4s) | 33–68 | Twenty NMR conformers require a model-selection rule. |

The local reference inventory is `SV/run_structure_validation.jl:28–37` and `pnas/si-appendix.tex:293–315`.

### 1PIN is the clearest failure of the proposed automatic procedure

The [protein-level InterPro Pfam record for Q13526](https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/Q13526/) assigns WW to residues 7–37. [CATH assigns 6–37](https://www.ebi.ac.uk/pdbe/api/mappings/cath/1pin). UniProt annotates 5–39, of which 6–39 are present in the cached coordinates.

I reran the first archived WW prediction using those independently defined alternatives.

| Reference selection | Reference length | Aligned | RMSD (Å) | Reference-normalized TM |
|---|---:|---:|---:|---:|
| Historical chain | 153 | 27 | 1.64 | 0.16012 |
| Pfam 7–37 | 31 | 27 | 1.64 | 0.57969 |
| CATH 6–37 | 32 | 27 | 1.64 | 0.57099 |
| Resolved UniProt 6–39 | 34 | 27 | 1.64 | 0.55262 |

The relevant coordinates are in `SV/data/PF00397/reference/1PIN_A.pdb:1–284`.

This is a useful result for the referee response. The RMSD remains identical, while defensible domain definitions move TM by approximately 0.027. That spread exceeds the historical WW generated-versus-stored margin.

### 1ZAA and 1FXL require a repeat-selection policy

For the first archived zf-C2H2 prediction, I obtained the following results.

| Zinc finger | Reference-normalized TM | Query-normalized TM |
|---|---:|---:|
| C 5–29 | 0.57542 | 0.53748 |
| C 35–57 | 0.55567 | 0.55567 |
| C 63–85 | 0.50906 | 0.50906 |

Source coordinates are `SV/data/PF00096/reference/1ZAA_C.pdb:19–230,267–464,501–693`.

Picking whichever finger gives the highest score introduces another optimization into the evaluation. I would score every eligible repeat, average repeat-specific scores within each observation, and report the individual-repeat sensitivity.

For RRM, [1FXL is HuD](https://www.rcsb.org/structure/1FXL), with two RRMs in the deposited construct. The first generated prediction scores 0.80779 and 0.84092 against the two PDBe-defined domains respectively.

There is an additional identifier trap. The HuD protein is author chain A but mmCIF `struct_asym_id` B. For 1ATP, author chain E corresponds to mmCIF label A. A migration to mmCIF that assumes the identifiers are interchangeable will silently select incorrect chains.

### 1E4S is already recoverable

I verified that the cached `1E4S_A.pdb` ATOM records exactly match model 1 of the full archive. The depositor identifies model 1 as the representative conformer.

See `SV/data/PF00711/reference/1E4S.pdb:64–69,196–730`.

Use model 1 for the primary analysis. Evaluate the other 19 conformers as a sensitivity analysis if necessary. Fix the downloader at `SV/run_structure_validation.jl:104–114`, which currently discards model boundaries.

### 1ATP has a quieter extraction error

The [original 1ATP coordinates](https://files.rcsb.org/download/1ATP.pdb) contain phosphothreonine at E197 as a `HETATM`. The cached reference jumps from E196 to E198 at `SV/data/PF00069/reference/1ATP_E.pdb:1499–1513`.

The current downloader retains only `ATOM` records. The revised extraction needs an explicit modified-polymer-residue policy.

**Phase 2 needs a versioned reference manifest** containing annotation source and release, accession, both chain identifiers, author residue ranges, observed residues, repeat, model, modified-residue policy and coordinate hash. Include a documented fallback for missing Pfam assignments. SIFTS is updated weekly, so live lookups alone do not provide reproducibility. [PDBe SIFTS documentation](https://www.ebi.ac.uk/pdbe/docs/sifts/index.html).

## 4. Primary normalization — lead with the experimental domain

My recommendation is **TM-score normalized by the length of the independently defined, experimentally observed reference domain**, with the query-normalized score reported alongside it.

Keep three distinct measurements.

1. Domain-reference-normalized TM as the primary measure of target-domain recovery.
2. Query-normalized TM against that same extracted domain as a sensitivity measure.
3. Historical whole-chain-reference-normalized TM for comparison with the submitted manuscript.

Cropping the reference requires rerunning the alignment. TM-score depends on both the normalization length and its associated distance scale. A denominator substitution cannot recover the revised score. [Zhang and Skolnick, 2005](https://doi.org/10.1093/nar/gki524).

### The strongest referee objection

**The proposed primary metric can systematically reward SA for producing longer, alignment-length sequences while penalizing natural sequences whose residues the pipeline has removed.**

I found a more serious problem than the length difference identified in revision 1.

Consider the first stored Pkinase sequence, WEE1_HUMAN/299–569.

| Representation | Residues |
|---|---:|
| Original ungapped Pfam seed segment | 271 |
| Cleaned sequence submitted for folding | 243 |
| Residues in the archived ESMFold prediction | 243 |

I verified the archived prediction's sequence against the cleaned FASTA. **Twenty-eight actual residues have been deleted.**

The evidence is in:

- `code/pfam-families/data/PF00069/PF00069_seed.sto:89`
- `code/pfam-families/data/PF00069/stored_sequences.fasta:1–2`
- `code/src/Protein.jl:144–160`
- `code/pfam-families/run_pfam_families.jl:230–247,344–350`
- `SV/data/PF00069/structures/stored/WEE1_HUMAN_299-569.pdb:1934`

Removing high-gap alignment columns also removes legitimate insertions from individual proteins. The resulting sequences cannot automatically be interpreted as intact natural domains.

This is where new folds are scientifically necessary. Preserve the existing stored condition as the alignment-filtered control, and add intact, ungapped natural domain sequences as a separate positive control. Examine length-matched comparisons and both coverage fractions.

Query normalization alone cannot fix this problem. It introduces its own bias by allowing a short fragment to score well against a larger domain.

Finally, demote TM > 0.5 to a descriptive threshold for the short families. The frequently cited [Xu and Zhang significance analysis](https://academic.oup.com/bioinformatics/article/26/7/889/213219) excluded proteins below 80 residues from its relevant calibration datasets. Applying that interpretation directly to a 23-residue zinc finger is difficult to defend.

## 5. Gate C is still incorrectly defined

I would replace *manuscript claim preservation* with **manuscript claim reassessment**.

Three existing claims already need correction independently of the backend.

### The six-of-eight result

The historical ESMFold TM means favor SA in **eight of eight** families. Six comparisons have unadjusted \(p<0.05\).

Applying BH across those eight TM comparisons changes Defensin_beta from \(p=0.04617\) to \(q=0.06156\). That leaves **five of eight** significant before changing the references or accounting for chain dependence.

See `SV/results/statistical_tests.csv:2–9`, `SV/analyze_structure_results.jl:185–198,332–345`, and `pnas/main.tex:75,85,152`.

Specify the hypothesis family in advance. Apply the correction to valid tests that account for chain dependence. BH cannot repair pseudoreplication.

### The 0.999 concordance is extremely weak evidence

I reproduced the correlation using the archived aggregate CSVs. I then deliberately reversed the AF2 generated and stored labels within every family.

| Comparison | Pearson \(r\) |
|---|---:|
| Published condition ordering | 0.999387 |
| Every AF2 condition ordering reversed | **0.989464** |

Every generated-versus-stored conclusion can be reversed while retaining apparently extraordinary concordance.

The calculation pools 16 family-condition means at `SV/analyze_af2_results.jl:439–465,480–489`. The inputs are `SV/results/statistical_tests.csv:2–9` and `SV/results/af2_statistical_tests.csv:2–9`.

Report agreement in within-family contrasts and matched per-sequence predictions. Retain the aggregate correlation only as a description of between-family score variation.

### Figure 5 already contradicts its caption

The submitted figure labels Pkinase at 1.5 Å and Defensin_beta at 1.8 Å. The manuscript claims sub-angstrom RMSD for every family.

Worse, the v2 renderer hard-codes those annotations at `SV/render_structure_figure_v2.py:25–36`.

The same contradiction appears in the rendered submission, page 16 of :codex-file-citation{path="/Users/jdv27/Desktop/julia_work/SA-Protein-Modeling-Study/reviews/main-2.pdf" purpose="source"}, and in `pnas/main.tex:75,221–222`.

Regenerate the gallery from the scored observation table, use the same reference domains as the ensemble analysis, and identify representative selection and aligned coverage explicitly. The current PyMOL procedure removes unaligned reference regions at `SV/render_structure_figure.py:76–86`.

### Gate B cannot certify Gate C

A sample of 100–160 predictions distributed across 32 family-condition cells provides roughly three to five observations per cell before stratification. Deliberately oversampling extremes further limits population inference.

That is an engineering validation sample. It cannot establish preservation of small family-level effects.

If the eight-family comparison will combine historical SA predictions with newly folded consensus controls, I would rerun the relevant legacy conditions on the same backend. At the proposed throughput, even all 1,272 unique legacy sequences would take approximately 8.5 hours.

Define the failure rule in advance. If equivalence fails, report the historical analysis separately and use a consistent backend for the revised comparisons.

## 6. Remaining execution problems and unnecessary work

| Issue | Required change |
|---|---|
| AF2 recovery | I verified that archived `PF00069_stored_2` matches its 257-residue input. Including it changes the stored historical TM mean from 0.671008 to 0.670557. Recover it before Phase 2. See `SV/colabfold_input/PF00069/stored.fasta:3–4` and `SV/analyze_af2_results.jl:112–129`. |
| Consensus control | Regenerate it during Phase 1. The script calculates consensus novelty from pre-decoding PCA vectors, while SA is reprojected from decoded sequences. Preserve the PCA vectors as well as FASTAs. See `code/baselines/run_consensus_baseline.jl:137–171,203–208`. |
| Consensus regression | Both regression scripts assign arbitrary distinct ranks to ties through double `argsort`. Consensus identities contain many ties. Use tie-aware ranks and chain-aware uncertainty. See `code/analysis/consensus_tm_regression.py:26–32` and `consensus_plddt_regression.py:15–27`. |
| Generated-sequence protocol | The manuscript specifies ceiling for generation temperature, while the implementation rounds. This changes Pkinase from 6 to 7 and zf-C2H2 from 9 to 10. Resolve before generating new families. See `pnas/main.tex:122,150` and `code/pfam-families/run_pfam_families.jl:263–266`. |
| Sampling | Plan chain-clustered inference now. The historical first 50 cover ten chains. For new SA conditions, use two samples from each of 30 chains if affordable. See `code/pfam-families/run_pfam_families.jl:69–90`. |
| Held-out controls | Define the holdout before fitting PCA, constructing memory, estimating consensus or fitting baselines. Distinguish training sequences, intact natural sequences and held-out natural sequences. |
| Expanded benchmark | Specify which methods are folded, how families without experimental structures are retained, and how failures enter denominators. The current structure driver supports four conditions at `SV/run_structure_validation.jl:275–281`. |
| AF2 scope | Decide explicitly whether consensus receives AF2 predictions. The existing ColabFold driver supports only generation and stored sequences, and omits Defensin_beta from its family list at `SV/colabfold_predict.py:33–43`. |

The last two issues are direct reviewer requirements. Reviewer 1 requests all-method structural distributions, held-out positives and dependence-aware analysis. Reviewer 2 requests the consensus folding control. See pages 2 and 4 of :codex-file-citation{path="/Users/jdv27/Desktop/julia_work/SA-Protein-Modeling-Study/reviews/PNASNEXUS-2026-01356 - Decision and Reviewer Reports - 2026-11-02.pdf" purpose="source"}.

### What I would cut for February

- **Cut the exhaustive CPU process/thread grid.** Establish single-process CPU and MPS performance, then investigate additional CPU workers only if throughput warrants it. A one-day feasibility test should answer whether the backend works and whether it is remotely fast enough.
- **Cut unconditional investigation of every numerical threshold crossing.** Record them all. Investigate systematic shifts, substantial discrepancies and crossings that alter conclusions.
- **Cut the fixed 24-second criterion as a universal gate.** It assumes approximately 50,000 predictions, uninterrupted operation and no retries. Recompute the budget from the deduplicated workload and measured length distribution.
- **Cut elaborate reference automation for the original eight.** A manually audited, versioned eight-family manifest is sufficient. Automate once the expanded evaluation protocol is settled.

The five-family pilot should include a family without an adequate experimental reference. Otherwise it never exercises one of the most important failure paths.

One scheduling qualification remains. `reviews/extension-request-email.txt:7–9,25–27` documents a February 1 extension request. The decision letter states January 1. I am treating February as the planning assumption because the repository does not establish that the extension was granted.

## The three changes that matter most

1. **Repair the natural-sequence control.** Fold intact natural domains separately from alignment-filtered stored sequences. The WEE1 deletion demonstrates why correcting TM normalization alone is insufficient.

2. **Freeze an explicit domain-scoring protocol.** Resolve repeat selection, missing annotations, modified residues and NMR model selection. Lead with experimental-domain-normalized TM and report query normalization, coverage and sensitivity alongside it.

3. **Replace claim preservation with claim reassessment.** Use chain-aware statistics, prespecified multiplicity correction, meaningful predictor agreement measures and a common backend for the revised primary comparisons. Accept that the original headline counts may change.

## Approval decision

**Yes, I approve revision 2 to start.**

Proceed immediately with provenance, historical recovery, reference adjudication and the time-boxed backend feasibility test.

**I would not approve scaling yet.** The release conditions are an audited scoring protocol, a valid natural-control design, and a complete five-family pilot demonstrating the actual reviewer-facing comparison.

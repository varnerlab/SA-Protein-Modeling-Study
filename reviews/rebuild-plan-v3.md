# Structure pipeline rebuild, revision 3

Codex approved revision 2 to start but withheld approval for the folding campaign. This revision
adopts its corrections. Phase 3 is a stub until the Colab GPU question is answered. Nothing in
Phases 0 through 2 needs a GPU or any new folding.

## Principle

Fix the measurement before scaling it. Recover before refolding. Archive from the first run.

## Phase 0, provenance, starts immediately

- Freeze the archived predictions read-only. Never overwrite them.
- Key predictions by cleaned sequence plus inference configuration. Key scores separately by
  prediction, reference, alignment binary, and scoring convention.
- Record the TM-align binary hash, argument order, and output format now. The default five-decimal
  output and the compact `-outfmt 2` four-decimal output differ by enough to fail Gate A for no
  real reason.

## Phase 1, recover what exists, no new folding

- Rebuild per-structure observations from the 1,576 archived ESMFold PDBs, 1,272 unique sequences.
- Gate A: reproduce the 32 aggregate rows to 1e-8. Codex already did this, so it should pass.
  Specify sample standard error, strict greater-than comparisons, and exact integer threshold counts.
  Time-box unexplained discrepancies to half a day, then classify rather than chase them.
- All 32 historical rows use all-atom pLDDT, so Gate A has no convention ambiguity. For the revised
  analysis switch to mean C-alpha pLDDT as primary and keep all-atom as a sensitivity analysis.
- Regenerate and archive the consensus-with-noise sequences, preserving the pre-decoding PCA vectors
  as well as the FASTA, because consensus novelty is computed from those vectors while SA is
  reprojected from decoded sequences.
- Recover the missing AlphaFold2 `PF00069_stored_2` prediction and fix the prefix matching that lets
  `_1` match `_10`.

## Phase 2, fix the measurement

Four prerequisites, in this order, before any revised number is looked at:

1. Resolve AlphaFold2 sequence matching.
2. Resolve reference identity, model selection, and domain boundaries.
3. Define the sampling unit and the multiple-testing family.
4. Freeze the primary scoring rule.

Then:

- Build a hand-audited, versioned eight-family reference manifest. Automation is the wrong tool for
  eight structures whose annotations are ambiguous. Record annotation source and release, accession,
  both author and mmCIF chain identifiers, residue ranges, observed residues, repeat, model number,
  modified-residue policy, and coordinate hash.
- Known cases: 1PIN has no PF00397 assignment at PDBe and needs a documented fallback; 1ZAA has
  three zinc fingers and 1FXL two RRM domains, so score every eligible repeat and average within an
  observation rather than taking the best; 1E4S model 1 is the representative conformer and the
  cached file already matches it; 1ATP loses phosphothreonine E197 because the downloader keeps only
  ATOM records.
- Rerun the alignments against the cropped domains. A denominator swap cannot recover the score,
  because the distance scale depends on the normalization length.
- Lead with TM normalized by the observed reference domain. Report query-normalized TM against that
  same domain, plus coverage and aligned length. Keep whole-chain normalization for comparison with
  the submitted manuscript.
- Demote TM greater than 0.5 to a descriptive threshold for the short families. Its calibration
  excluded proteins under 80 residues, which covers most of this benchmark.

## Phase 2b, claim reassessment, not claim preservation

Three claims need correcting independently of the rebuild:

- Six of eight. The means favour SA in eight of eight, six significant unadjusted, five after
  Benjamini-Hochberg. Apply the correction the Methods already claims, to tests that respect chain
  dependence. Correction cannot repair pseudoreplication.
- The 0.999 predictor concordance. Reversing every AlphaFold2 label still gives 0.989, so the
  statistic cannot detect disagreement about the result it is cited for. Report within-family
  contrasts and matched per-sequence predictions instead.
- Sub-angstrom RMSD. Figure 5 is hard-coded with Pkinase at 1.5 and Defensin_beta at 1.8 angstroms
  while the text claims sub-angstrom throughout. Regenerate the gallery from the scored observation
  table using the same reference domains, and state the representative-selection rule.

## Phase 2c, the natural-sequence control

Alignment-column filtering deletes real residues. WEE1_HUMAN/299-569 goes from 271 residues in the
seed to 243 folded. Generated Pkinase sequences are all exactly 262. The stored condition is
therefore not an intact natural control, and no normalization fix repairs that.

- Keep the existing stored sequences as the alignment-filtered condition, named as such.
- Add intact ungapped natural domains as a separate positive control. This needs new folding.
- Report length-matched comparisons and both coverage fractions.
- Define the held-out natural set before fitting PCA, building memory, or estimating consensus.

## Phase 3, backend feasibility, stub

Hugging Face `EsmForProteinFolding` with `biohub/esmfold_v1`. Skip fair-esm, which is archived,
wants Python 3.9, and builds a CUDA extension. Drop the MPS and process-by-thread work.

Pending the Colab answer. If an L4 or A100 is available, run Gate B at FP32 there. If only a T4,
run Gate B on the Mac at FP32 and use the T4 at FP16 for bulk, after measuring the FP16 difference
on about 30 structures. Run this phase alongside Phase 2 rather than after it.

## Phase 4, backend equivalence

- Gate B: 100 to 160 stratified paired refolds. Compare old against new structures directly, not
  only their scores against a shared reference.
- Gate B cannot certify small family-level effects, roughly three to five observations per cell. It
  is an engineering check. Define the failure rule in advance.
- If revised comparisons mix archived SA predictions with newly folded controls, refold the 1,272
  unique legacy sequences on one backend instead. That is hours, not days, on a GPU.
- Record every threshold crossing. Investigate only systematic shifts, large discrepancies, and
  crossings that change a conclusion.

## Phase 5, controls and pilot

- Fold the consensus-with-noise control for the eight families, which Reviewer 2 asked for.
- Spread structural sampling across all 30 chains, two per chain, instead of the first 10.
- Resolve the generation-temperature discrepancy first. The manuscript says ceiling, the code
  rounds, which moves Pkinase from 6 to 7 and zf-C2H2 from 9 to 10.
- Pilot five deliberately diverse families, including one with no adequate experimental reference,
  so that failure path gets exercised while it is cheap.
- Decide which methods get folded, whether consensus gets AlphaFold2, how families without
  structures are retained, and how failures enter denominators. The current ColabFold driver
  handles only generation and stored, and omits Defensin_beta.

## Phase 6, the scale decision

Recompute the folding budget from the deduplicated workload and the measured length distribution.
Do not carry the 24-second figure forward as a gate; it assumed 50,000 predictions with no
deduplication and no retries.

## Also fix

Tie handling in both consensus regression scripts, which assign arbitrary ranks through a double
argsort. One authoritative figure path writing into `pnas/figs`.

## Still open

Route B against route C. Phase 6 decides what C can afford, and a GPU makes C more likely than the
CPU estimates suggested.

# ESMFold backend review

**Recommendation: HOLD the production run.**

The reconstructed sequences in the existing archive are correct. However, the backend lacks several safeguards that made the older audit trustworthy. I reproduced two particularly serious defects using in-memory tests.

- A cached PDB containing just **one Cα for a 36-residue input** was accepted with `status=ok`.
- Simulating three failed TM-align comparisons changed the actual Gate B result from **FAIL to PASS**, while reporting zero malformed or missing observations.

I reviewed all three scripts, the five prior audit scripts, the original Julia implementation, the installed Transformers implementation, and the saved Gate B evidence. I did not modify the repository or launch any predictions.

## 1. Input reconstruction — independently verified

This was my highest-priority check.

### What the archived digest actually covers

[replay_structures.py:64–83](code/analysis/archive_audit/replay_structures.py#L64) constructs the one-letter sequence from the archived Cα records, checks it against the allowed source sequences, and hashes that reconstructed sequence.

Consequently, `sequence_sha256` represents the cleaned sequence present in the archived coordinates. It is not an independently recorded digest of the original HTTP request.

The original [run_structure_validation.jl:178–201](code/structure-validation/run_structure_validation.jl#L178) uppercases the input and retains the 20 standard amino acids. The new `clean_sequence()` implements the same rule for these inputs.

I checked the reconstruction independently against the source FASTA files. For bootstrap observations, I also reproduced the original `MersenneTwister(42)` sampling procedure from [run_structure_validation.jl:230–233](code/structure-validation/run_structure_validation.jl#L230). This is stronger than the older replay audit, which checked bootstrap membership in the stored set.

| Check | Result |
|---|---:|
| Archived ESMFold observations | 1,576 |
| Distinct reconstructed sequences | 1,272 |
| Reconstructed digest mismatches | **0** |
| Cleaned source FASTA mismatches | **0** |
| Bootstrap index mismatches across 400 draws | **0** |
| Raw FASTA sequences differing from cleaned inputs | 434 |
| Archived prediction file checksum mismatches | **0** |
| Unexpected chain, numbering, insertion or alternate-location layouts | **0** |

I also checked for nonstandard residues, HETATM records, multiple models, TER boundaries, nonfinite coordinates and out-of-range confidence values in the archived predictions. None produced a discrepancy.

**Conclusion:** The current reconstruction is sound. The production code does not enforce the checks that establish this.

---

# 2. Production launch blockers

## B1. Archived sequence identity is never enforced

**Files:** [make_manifest.py:40–54](code/structure-validation/esmfold-backend/make_manifest.py#L40), [66–82](code/structure-validation/esmfold-backend/make_manifest.py#L66), [155](code/structure-validation/esmfold-backend/make_manifest.py#L155), [fold.py:285–303](code/structure-validation/esmfold-backend/fold.py#L285)

`make_manifest.py` copies the archived digest into the manifest. `fold.py` calculates another digest after cleaning. Neither compares them.

The reconstruction also accepts several malformed PDB layouts.

| Input defect | Current behavior |
|---|---|
| Unknown three-letter residue | Converts to `X`, which cleaning subsequently deletes |
| Alternate Cα locations | Can duplicate a residue |
| Multiple chains or models | Concatenates their Cα records |
| Insertion codes | Ignores the distinction |
| Missing residue or numbering gap | Accepts the shorter sequence |
| HETATM residue | Omits it |
| TER boundary | Continues collecting residues |
| Short ATOM record | Silently skips it |

A damaged prediction can therefore become a different, perfectly foldable protein while retaining its original archive identifiers.

The older [backend_check.py:119–123](code/analysis/structure_audit/backend_check.py#L119) explicitly verifies sequence digest, length and archived confidence. That protection has been lost.

**Fix:** Require strict reconstruction for archived ESMFold files, verify the archived file checksum, reject unexpected residue layouts, and require both the reconstructed and cleaned sequence digests to equal `archive_sequence_sha256`. Verify the expected digest again at the folding boundary.

For new production inputs, preserve the raw digest and explicitly account for every removed character. An unexpected residue deletion should stop preflight.

## B2. Missing observations can disappear before sampling

**File:** [make_manifest.py:66–82, 94–130](code/structure-validation/esmfold-backend/make_manifest.py#L66)

Missing PDB files and empty reconstructions trigger `continue`. Selection then operates on the reduced inventory. Repeated file paths are silently collapsed through `chosen`.

**Concrete failure:** If the lowest-confidence prediction in a family disappears, another prediction takes its place. The manifest can still contain 160 observations and look complete.

The older [replay_structures.py:86–127](code/analysis/archive_audit/replay_structures.py#L86) verifies inventory counts and uniqueness before accepting the result.

**Fix:** Validate the entire source inventory before selection. For this archive, require 1,576 observations, 1,272 distinct sequences, 32 family-condition cells, unique observation identifiers and unique archive paths. Produce an explicit rejection report and exit unsuccessfully on discrepancies.

Use equivalent independently established inventory expectations for the expanded production dataset.

## B3. Corrupt or incorrect PDBs are accepted as successful predictions

**File:** [fold.py:68–88, 314–350](code/structure-validation/esmfold-backend/fold.py#L314)

This is the most dangerous resume defect.

An existing file is accepted solely because its path exists. Newly generated files are published before validation. B-factor parsing silently ignores malformed records, and `status` is assigned `"ok"` without verifying the structure.

I exercised the actual control flow with simulated cached files.

| Cached content | Observed behavior |
|---|---|
| Correct 36-residue PDB | Accepted |
| Truncated PDB containing one Cα | **Accepted as 36-residue prediction** |
| Empty PDB | Crashed during progress logging |

A fully formed PDB for the wrong sequence would also be accepted. A file with nonfinite coordinates can pass because the parser never examines coordinates.

The older [backend_check.py:98–116](code/analysis/structure_audit/backend_check.py#L98) checks finite coordinates, atom masks, confidence bounds and output sequence identity.

**Fix:** Apply the same strict validation to fresh predictions and cache hits. Require exact sequence identity, expected residue and atom inventories, finite coordinates, valid B-factors and complete output. Record and verify the PDB SHA-256. Publish a prediction only after validation succeeds.

## B4. Configuration identity does not fully identify the model that ran

**File:** [fold.py:96–124, 154–168, 224–259](code/structure-validation/esmfold-backend/fold.py#L224)

The configuration digest is calculated at line 229. The weight hash is added afterward, and obtaining it is optional.

There are three problems.

- Changed checkpoint contents can reuse the same output directory.
- The separately downloaded `pytorch_model.bin` is not guaranteed to be the artifact selected by `from_pretrained()` for every supported model or revision.
- Device, precision and chunk size are recorded from arguments without verifying their effective values.

I confirmed that recomputing the digest from the saved complete `config` object produces `cfba1f29261a19c4`, whereas the directory is named `0c4db38c0c9d3032`. This follows directly from adding weight information after hashing.

The older [backend_check.py:65–90](code/analysis/structure_audit/backend_check.py#L65) verifies the expected weight digest and actual parameter precision and device.

**Fix:** Resolve and verify the exact checkpoint, model configuration and tokenizer artifacts before establishing cache identity. Include their hashes and effective runtime settings in that identity. Reject unverifiable or conflicting provenance on production runs.

The saved Gate B weight digest agrees with the older audit's expected digest. I found no evidence that Gate B used the wrong checkpoint.

## B5. Interrupted and successive runs can leave contradictory evidence

**Files:** [make_manifest.py:133–157](code/structure-validation/esmfold-backend/make_manifest.py#L133), [fold.py:215–261, 353–357](code/structure-validation/esmfold-backend/fold.py#L215), [compare_gateb.py:117–121, 185–190](code/structure-validation/esmfold-backend/compare_gateb.py#L185)

The output directory identifies the backend configuration but does not identify an individual experiment.

Every invocation overwrites `provenance.json` immediately. `observations.csv` is written only after the entire loop finishes.

Consider this sequence.

1. A complete production run exists.
2. Another manifest starts under identical settings.
3. Its provenance overwrites the previous provenance.
4. The process is interrupted before writing observations.
5. The previous observation table remains alongside the new provenance.

`compare_gateb.py` accepts that table without checking its relationship to the manifest or provenance.

I found an existing example of shared-directory contamination. The Gate B directory contains **148 PDB files for 147 distinct Gate B inputs**. The extra file belongs to the smoke test. It does not affect the current comparison because that comparison follows the CSV, but counting or scanning the directory would produce a different inventory.

The manifest, provenance, observation table and comparison table are also written directly to their final filenames. An interrupted CSV write can leave a syntactically valid prefix.

**Fix:** Separate the reusable prediction cache from individual experiment directories. Preserve an immutable manifest snapshot, its digest, the selected row count and any limit. Write metadata and tables atomically, checkpoint validated results incrementally, and publish a completion marker only after reconciling every requested observation with its validated output.

## B6. Gate B can pass with missing comparisons

**File:** [compare_gateb.py:74–96, 136–176, 192–233](code/structure-validation/esmfold-backend/compare_gateb.py#L192)

This is a demonstrated false-positive acceptance bug.

When TM-align returns a nonzero exit code, `tmalign()` returns `None`. A failed direct comparison retains `comparison_status="ok"` and is excluded from `scored`. Missing reference comparisons likewise disappear from the TM-difference distribution.

I simulated three failed direct alignments among the actual disagreements, leaving the other real comparisons unchanged.

| Result | Complete comparison | Three simulated failures |
|---|---:|---:|
| Requested observations | 160 | 160 |
| Scored observations | 160 | 157 |
| Direct TM ≥ 0.99 | 150 | 150 |
| Agreement fraction | 93.75% | **95.54%** |
| Reported malformed or missing | 0 | **0** |
| Gate decision | FAIL | **PASS** |

I also confirmed that a single favorable observation can pass the gate and that a missing reference can escape the failure count.

Additional problems include:

- Archived TM-score replay disagreement is printed but never causes failure.
- Archived all-atom confidence is not compared with its recorded historical value.
- Atom-count discrepancies are checked only among successfully aligned rows.
- TM-align output is not checked for complete normalization fields, valid ranges or expected chain lengths.

**Fix:** Require exact reconciliation against the intended manifest before computing acceptance statistics. Every required comparison must succeed, and every replay must agree within its predefined tolerance. Any missing, malformed or unverified comparison must prevent acceptance.

## B7. The observation CSV mixes incompatible pLDDT units

**Files:** [fold.py:335–341](code/structure-validation/esmfold-backend/fold.py#L335), [compare_gateb.py:44–64, 144–153](code/structure-validation/esmfold-backend/compare_gateb.py#L144)

`fold.py` records raw 0–1 B-factors in fields named `mean_plddt_all_atom` and `mean_plddt_ca`, alongside archived confidence values expressed in 0–100 points.

`compare_gateb.py` independently rereads the PDBs and correctly rescales them. A downstream analysis consuming `observations.csv` directly does not receive that protection.

The consequence is measurable on the saved Gate B data.

| Strict confidence threshold | Observations above 70 |
|---|---:|
| Raw `mean_plddt_all_atom` column | **0** |
| Correctly scaled all-atom confidence | 127 |
| Correctly scaled Cα confidence | 146 |

There is also a real threshold crossing that the comparison script does not explicitly flag. [RRM bootstrap observation 24](reviews/evidence-audit/backend/gateb_comparison.csv#L85) moved from 70.041 to 69.972 all-atom points. Its Cα confidence remained above 70.

**Fix:** Publish explicitly named confidence columns in points, retain raw values under unambiguous names, and validate the expected scale. Record strict threshold crossings separately for each confidence convention.

## B8. The new comparison implements a different scoring protocol

**Files:** [make_manifest.py:99–116](code/structure-validation/esmfold-backend/make_manifest.py#L99), [compare_gateb.py:146–175, 192–209](code/structure-validation/esmfold-backend/compare_gateb.py#L146)

The new implementation reproduces the submitted manuscript's historical scoring conventions. The established [structure audit protocol](reviews/evidence-audit/structure/protocol.md#L17) and [older Gate B protocol](reviews/evidence-audit/controls/protocol.md#L9) specify different primary measurements.

| Convention | Established structure audit | New backend comparison |
|---|---|---|
| Primary confidence | Cα | All atoms |
| Reference | Reviewed observed domains | Historical whole chain |
| Panel selection | Distinct digests within cells | Distinct archive files |
| Confidence threshold cases | Cα | All atoms |
| TM threshold cases | Reference domain | Whole chain |

Only 79 observations overlap between the older fixed 128-observation panel and the new 160-observation panel.

I rescored the existing 160 local predictions against the older audit's primary reference domains using the bundled TM-align executable.

| Reference convention | Archived observations above 0.5 | Local observations above 0.5 |
|---|---:|---:|
| Historical whole chain | 94 | 94 |
| Reviewed reference domains | **154** | **154** |

The reference choice changes 60 classifications on this panel. That difference is entirely independent of folding quality.

**Fix:** Preserve historical whole-chain scores for replay. Use the reviewed domain definitions, repeat averaging and Cα confidence conventions from `score.py` and `summarize.py` for revised analyses that follow that protocol. Keep the two engineering tests separately identified.

This blocks using the new comparison outputs directly as revised manuscript measurements.

---

# 3. Additional defects that do not independently block CPU/FP32 folding

| File and lines | Defect and consequence | Fix |
|---|---|---|
| [fold.py:297–301, 328–333, 359–370](code/structure-validation/esmfold-backend/fold.py#L359) | Failed and skipped records lack `seconds`. I reproduced `KeyError('seconds')` after CSV writing in both cases. Skipped records also escape the failure count. | Initialize every result field, count skipped rows separately and exit unsuccessfully on unresolved observations. |
| [fold.py:303–318, 359–367](code/structure-validation/esmfold-backend/fold.py#L303) | Disk cache hits are reported as newly folded. In-memory duplicates inherit the original inference time, potentially inflating downstream timing totals. | Distinguish inference, disk reuse and in-memory reuse. Record zero inference time for reuse. |
| [compare_gateb.py:99–105](code/structure-validation/esmfold-backend/compare_gateb.py#L99) | The percentile function rounds to the nearest ordered observation. The older fixed protocol specifies linear interpolation. The actual all-atom 95th percentile is 0.253092 with interpolation versus the reported 0.246073. | Use the established linear quantile calculation. The present acceptance decision is unchanged. |
| [compare_gateb.py:177–181](code/structure-validation/esmfold-backend/compare_gateb.py#L177) | `value or float("nan")` displays legitimate zero differences as missing. The saved comparison has 40 zero reference-TM differences. | Test explicitly for `None`. The CSV values themselves are correct. |
| [fold.py:187, 202](code/structure-validation/esmfold-backend/fold.py#L187) | The CLI advertises `bfloat16`, but the installed Transformers PDB serializer directly converts tensors to NumPy. I reproduced `Got unsupported ScalarType BFloat16` using a dummy tensor. | Disable that option until validated or convert floating outputs to FP32 before serialization. This would be a blocker for a BF16 run. |

---

# 4. Concerns investigated and cleared

### Recycling semantics — correct

I checked the installed Transformers source at `modeling_esmfold.py:1881–1901`.

| Argument | Trunk passes |
|---|---:|
| Omitted | 4 |
| `--num-recycles 0` | 1 |
| `--num-recycles 3` | 4 |
| `--num-recycles 4` | 5 |

[fold.py:226–228](code/structure-validation/esmfold-backend/fold.py#L226) records the correct resolved count. The pinned checkpoint has `max_recycles=4` and `chunk_size=null`. The saved Gate B configuration is consistent with those defaults.

### Observation multiplicity — correct on the completed panel

I verified the manifest, observations and comparison rows in order, including archive identifiers, sequence digests and reconstructed output sequences.

- All 160 requested observation identities are preserved.
- Each repeated cleaned sequence points to the same prediction.
- All 32 family-condition cells retain five observations.
- No observations were reordered or lost during the completed round trip.

The in-memory deduplication logic preserves multiplicity correctly for successful predictions. The missing safeguards concern incomplete inputs, interrupted runs and unvalidated cache reuse.

### Historical TM-align normalization — correct

The original Julia code and `replay_structures.py` use the prediction first and reference second, then extract `Chain_2`.

The new reference comparison follows that convention. The archived reference replay deviation is zero.

For direct comparison, the new code puts the archive first and takes `Chain_1`. The older backend puts the archive second and takes `Chain_2`. Both normalize by archived length. I repeated the direct alignments in the older argument order and obtained identical scores on all 160 observations.

### Historical confidence rescaling — correct in the comparison script

The `< 1.5` rule in `compare_gateb.py` agrees with the original Julia all-atom calculation for these PDBs. Computing both all-atom and Cα means is appropriate. The defect is the mixed-unit observation CSV and the choice of primary metric.

### Atomic PDB replacement — correctly implemented for a single writer

Writing `.partial` followed by `os.replace()` protects against an ordinary interruption during the file write. An exception during inference does not ordinarily publish a new PDB.

That protection does not establish that an existing or newly serialized file contains a valid prediction, and simultaneous writers share the same temporary filename.

---

# 5. Gate B and the launch decision

The existing [Gate B report](reviews/evidence-audit/backend/README.md#L25) correctly acknowledges that the direct structural criterion was missed.

| Unit | Agreement | Required | Decision |
|---|---:|---:|---|
| Requested observations | 150/160 = 93.75% | 95% | **FAIL** |
| Distinct sequences | 140/147 = 95.24% | 95% | PASS |

The earlier fixed-panel audit also failed its direct structural criterion, as recorded in [backend_summary.csv](reviews/evidence-audit/controls/backend_summary.csv).

These results do not establish that local ESMFold is unusable. They do establish that archived and local predictions should not be treated as interchangeable when estimating manuscript effects.

I would require the following before production:

1. Enforce input identity, inventory completeness and explicit cleaning rules.
2. Validate every newly generated and reused prediction.
3. Bind cache identity to verified model artifacts and effective settings.
4. Separate experiment provenance from the prediction cache and make completion crash-safe.
5. Correct confidence units and enforce complete, sequence-verified comparisons.
6. Run a small interruption-and-resume test with deliberately missing, truncated and incorrect files.
7. Use a consistent backend across every arm of each revised comparison, with the intended domain-scoring protocol.

The existing predictions are useful validation material. There is no reason to discard them solely because these safeguards are missing.

**Final verdict: No. The current code is not safe to launch for a four-to-eleven-day manuscript production run.**

I’ll check the repository and current package sources, then separate what the archived files can establish from what needs a benchmark on the M3 Ultra. I’ll keep the review read-only.

I’ll use the PDF skill to check the reviewer reports and submitted manuscript against the plan, especially which comparisons need new folds and which can be recovered from disk.

I found 1,576 ESMFold prediction files. The 2,862 count includes AF2 files and references. I also ran the bundled TM-align on three archived examples. For WW, the same alignment scored 0.580 against the query length and 0.160 against the reference length, which helps explain the reviewer’s concern.

The upstream install instructions confirm a CUDA build dependency in the pinned OpenFold release. I also found a separate Python compatibility issue in the local Torch environment. I’m checking the Transformers v1 port and the differences that could change the scores even when inference succeeds.

I found a result that affects the manuscript directly. Across all 50 generated and 37 stored Pkinase structures, the mean TM-score favors SA with reference-length normalization and favors stored sequences with query-length normalization. I’ll include both results and explain how to separate that sensitivity from changes in the folding model.

The two sets of CSVs contain the same 32 aggregate rows. I also checked the archived confidence values and found that the main figure and the consensus analysis average different atoms. I’ll give separate pass criteria for replaying the archive, testing a new backend, and deciding whether a manuscript claim still holds.

# Technical review of the structure-validation rebuild

**I would reject the plan as written, but keep its objective of running ESMFold v1 locally.** The proposed installation is incompatible with the documented upstream environment, the parallelism model is inappropriate, and the reproducibility gate cannot work as specified.

More importantly, I found a problem with the existing structural comparison that changes the interpretation of some manuscript results. That deserves attention before expanding the benchmark.

I inspected the repository, submitted manuscript, reviewer reports, current upstream package sources, and model distribution. I also ran the existing TM-align executable against archived predictions. I did not install anything, write code, modify files, or perform new folding inference.

## 1. Local ESMFold v1 on Apple Silicon

**Step 1 is the wrong starting point.**

There is an important distinction between whether ESMFold's inference mathematics requires CUDA and whether its original software distribution requires CUDA.

### What actually breaks

| Component | Finding |
|---|---|
| `fair-esm` | Latest PyPI release is 2.0.0, dated November 1, 2022. The upstream repository is archived. |
| Python | The ESMFold installation instructions specify Python ≤3.9. PyTorch 2.10 requires Python ≥3.10. |
| OpenFold | The pinned revision invokes `nvcc` during installation and builds a CUDA extension. |
| Python 3.11+ | The original ESMFold configuration classes use mutable dataclass defaults that raise an import-time error. |
| CPU inference | An upstream CPU path exists, provided the installation and precision issues are resolved. |
| MPS inference | No supported MPS path exists in the original inference script. |

The local Anaconda environment contains Python 3.12.13 and the native arm64 Torch 2.10.0 wheel. The default `python3` resolves to Homebrew Python 3.14.2. Neither matches the original documented environment.

Sources include the [fair-esm package and installation instructions](https://pypi.org/project/fair-esm/), [Torch 2.10 package metadata](https://pypi.org/project/torch/2.10.0/), and the [reported dataclass failure](https://github.com/facebookresearch/esm/issues/696).

The OpenFold problem is particularly concrete. Meta pins commit `4b41059694619831a7db195b7e0988fc4ff3a307`. Its [setup.py](https://github.com/aqlaboratory/openfold/blob/4b41059694619831a7db195b7e0988fc4ff3a307/setup.py) interrogates the CUDA compiler and builds `attn_core_inplace_cuda`. Its [attention implementation](https://github.com/aqlaboratory/openfold/blob/4b41059694619831a7db195b7e0988fc4ff3a307/openfold/utils/kernel/attention_core.py) imports that extension unconditionally.

Consequently, skipping compilation alone leaves another failure at import time.

The optimized CUDA attention operation is optional during ordinary inference. OpenFold also implements conventional attention in PyTorch. Meta's [inference script](https://github.com/Biohub/esm-archive/blob/main/scripts/fold.py) explicitly supports CPU inference and converts the ESM-2 backbone back to FP32.

That establishes that CPU inference is technically feasible. It does not establish compatibility of the unmodified package stack with this Mac.

### What I would use instead

**Start with Hugging Face Transformers' `EsmForProteinFolding` and the converted ESMFold v1 checkpoint.**

The former `facebook/esmfold_v1` model repository now redirects to [biohub/esmfold_v1](https://huggingface.co/biohub/esmfold_v1/tree/main). The checkpoint is available and the weight file is 8.44 GB.

This is a credible alternative because the Transformers implementation:

- Includes its own OpenFold-derived utilities and structure module.
- Avoids installing the original CUDA-dependent OpenFold package.
- Has a conversion procedure that transfers the original ESMFold parameters and checks predicted coordinates against the upstream model.
- Supports the current Python and PyTorch generation.

See the [Transformers ESMFold implementation](https://github.com/huggingface/transformers/blob/main/src/transformers/models/esm/modeling_esmfold.py), [conversion and verification procedure](https://github.com/huggingface/transformers/blob/main/src/transformers/models/esm/convert_esm.py), and [current installation requirements](https://huggingface.co/docs/transformers/main/en/installation).

My preferred order of investigation is:

1. Transformers ESMFold v1, CPU, FP32.
2. The identical checkpoint and implementation on MPS, initially FP32.
3. Linux/NVIDIA hardware with a pinned v1 implementation if the Mac is too slow.
4. Maintaining a patched fork of original ESMFold and OpenFold only if the converted checkpoint fails validation.

There is no reason to incur the maintenance cost of option 4 before testing option 1.

### How confident am I about MPS?

CPU inference through Transformers is a strong candidate. MPS is an empirical question. I found no authoritative end-to-end benchmark demonstrating this exact model, Torch 2.10, and M3 Ultra combination.

There is also a documented [Transformers ESMFold FP16 failure on macOS arm64](https://github.com/huggingface/transformers/issues/47470). It involves a different Torch version, so it is evidence for caution, rather than proof of a failure on this machine.

I would test MPS with CPU fallback disabled first. Then test with fallback enabled if necessary, recording which operations fall back. Synchronize MPS before stopping each timer. PyTorch documents both [fallback behavior](https://docs.pytorch.org/docs/2.10/mps_environment_variables.html) and [device synchronization](https://docs.pytorch.org/docs/2.10/generated/torch.mps.synchronize.html).

Do not assume CPU wins. The 80-core GPU deserves a real test.

I agree with rejecting ESMFold2 as a transparent replacement. It has a different language-model backbone and diffusion-based structure prediction architecture. [ESMFold2 architecture documentation](https://huggingface.co/docs/transformers/main/model_doc/esmfold2).

## 2. Memory and throughput

**Thirty-two independent CPU workers would be a serious mistake.**

The original model consists of approximately 3 billion language-model parameters and 690 million folding parameters, according to the [upstream model inventory](https://github.com/Biohub/esm-archive#available-models).

At FP32, using those rounded parameter counts:

| Resident model copies | Approximate weight memory alone |
|---:|---:|
| 1 | 14.8 GB |
| 2 | 29.5 GB |
| 4 | 59 GB |
| 8 | 118 GB |
| 16 | 236 GB |
| 32 | 472 GB |

These figures exclude activations, temporary tensors, framework overhead, initialization memory, and the operating system. The downloaded checkpoint size substantially understates FP32 runtime memory.

Even with explicit weight sharing, competing workers would contend for memory bandwidth.

### Sequence length matters nonlinearly

The [checkpoint configuration](https://huggingface.co/facebook/esmfold_v1/raw/main/config.json) specifies 48 folding blocks, a 128-dimensional pair representation, and four attention heads in triangular attention.

For a single sequence in FP32, representative tensor sizes are:

| Residues | One pair-state tensor | One unchunked triangular-attention score tensor |
|---:|---:|---:|
| 30 | 0.46 MB | 0.43 MB |
| 100 | 5.1 MB | 16 MB |
| 262 | 35 MB | 288 MB |
| 512 | 134 MB | 2.15 GB |
| 1,024 | 537 MB | 17.2 GB |

These are individual tensor sizes, not measured process peaks. Multiple tensors coexist during inference.

For the existing 23–262-residue benchmark, I would initially budget **20–30 GB per resident FP32 process**, with additional headroom during loading. That is a conservative planning allocation, not a measured requirement.

Chunking reduces attention workspace considerably. Persistent pair representations still scale quadratically, and substantial computations scale cubically. Seconds per residue is consequently a poor extrapolation metric.

### The right parallelism experiment

The M3 Ultra has 24 performance cores and eight efficiency cores. [Apple's hardware specifications](https://www.apple.com/newsroom/2025/03/apple-reveals-m3-ultra-taking-apple-silicon-to-a-new-extreme/).

I would benchmark these configurations initially.

| Model processes | Torch intra-operation threads per process |
|---:|---:|
| 1 | 8 |
| 1 | 16 |
| 1 | 24 |
| 2 | 12 |
| 4 | 6 |
| 8 | 3 |

Limit inter-operation and underlying numerical-library threading as well. PyTorch explicitly warns about [CPU oversubscription in multiprocessing](https://docs.pytorch.org/docs/2.10/notes/multiprocessing.html).

For MPS, start with one resident model and length-bucketed batches.

Measure completed sequences per wall-clock hour, peak memory, memory pressure, swap activity, and failure rate. Separate model-loading time from steady-state prediction time.

### What timing should you expect?

The best relevant published CPU measurement I found comes from ESMFold's first author. A 384-residue prediction took just over five minutes on an M1 MacBook Pro, versus 14.2 seconds on an NVIDIA V100. [Zeming Lin's dissertation, timing analysis](https://cs.nyu.edu/media/publications/ZemingLin-phd.pdf#page=153).

For initial scheduling on the M3 Ultra, I would use the following broad estimates for a warm, multithreaded CPU process.

| Input length | Provisional CPU time per sequence |
|---|---:|
| 30 residues | 3–15 seconds |
| 100 residues | 10–45 seconds |
| 262 residues | 30–150 seconds |

**These are engineering estimates.** I have not measured them on your machine. I would attach no credible MPS timing estimate until the first successful inference test.

Benchmark at 30, 80, 150, 262, and 400 residues, plus the longest intended new family. Use repeated predictions with several distinct inputs at each length. Two sequences are inadequate.

### What this means for the deadline

The existing script folds up to 50 sequences in each of four conditions. Reviewer 1's requested comparison implies approximately ten conditions when all baselines, consensus controls, and held-out natural sequences are included.

| Benchmark | Maximum prediction requests | At 10 s effective throughput | At 30 s | At 60 s |
|---|---:|---:|---:|---:|
| 100 families, four conditions | 20,000 | 2.3 days | 6.9 days | 13.9 days |
| 100 families, ten conditions | 50,000 | 5.8 days | 17.4 days | 34.7 days |
| 300 families, ten conditions | 150,000 | 17.4 days | 52.1 days | 104.2 days |

Effective throughput here means wall-clock seconds per completed prediction across the entire machine. These estimates exclude retries and allow no downtime. Deduplication will reduce the workload.

I would allocate at most 14 days of continuous folding for the first expanded benchmark. At 50,000 predictions, that requires an effective throughput of **24.2 seconds per prediction or better**.

Establish that threshold before committing to several hundred families.

## 3. The reproducibility gate is incorrectly specified

### The inventory is wrong

I counted the PDB files directly.

| Location under `code/structure-validation/data/` | PDB files |
|---|---:|
| `PF*/structures/` | **1,576** |
| `PF*/af2_sa_generation/` and `PF*/af2_stored/` | 776 |
| `af2/` | 501 |
| `PF*/reference/` | 9 |
| **Total** | **2,862** |

All 1,576 ESMFold files identify themselves as ESMFold v1 predictions in their PDB headers.

I also counted **1,272 distinct predicted amino-acid sequences**, reconstructed from the Cα records. There are independently 1,272 distinct PDB file hashes.

Thus, even a complete legacy refold needs approximately **1,272 predictions**, assuming deterministic reuse of identical inputs. The remainder represent repeated observations, principally from resampling and other duplicated sequences.

Preserve every observation in the statistical dataset while folding each unique input once.

### The original per-structure metrics are recoverable

Step 5 proposes comparing per-structure predictions against family aggregates. That is impossible.

I verified that the eight `structure_metrics.csv` files contain exactly the same 32 aggregate rows as `results/structure_validation_results.csv`.

However, the repository already contains most of the machinery needed to recover the missing observations:

- `analyze_structure_results.jl:103–153` — `collect_raw_metrics()`.
- `analyze_af2_results.jl:240–289` — equivalent ESMFold extraction.
- `code/analysis/consensus_tm_regression.py` — structure-indexed TM-score extraction.

The existing analyses compute individual values and then discard their identities and, ultimately, their values.

**Recover the complete original dataset before performing any new folding.**

The retired API prevents fresh predictions. It does not prevent regenerating the existing structural analysis from the archived coordinates. The plan overstates the immediate reproducibility failure.

### There is a subtle pLDDT incompatibility

`run_structure_validation.jl:68–86` averages B-factors across **all ATOM records**. It then rescales the result by 100 when appropriate.

The original API PDBs contain two-decimal B-factors on the 0–1 scale. I verified values ranging from 0.07 to 0.99 across the archive.

On the first WW generated structure:

| Calculation | Mean pLDDT |
|---|---:|
| All 277 atom records | 81.15 |
| 31 Cα records | 86.55 |

That is a difference of **5.4 pLDDT points from the same structure**.

The repository's `code/analysis/consensus_plddt_regression.py` uses Cα records, whereas the main structural analysis uses all atoms.

Furthermore, original [fair-esm v2.0.0](https://github.com/facebookresearch/esm/blob/v2.0.0/esm/esmfold/v1/esmfold.py) scales its prediction to 0–100. The current [Transformers implementation](https://github.com/huggingface/transformers/blob/main/src/transformers/models/esm/modeling_esmfold.py) retains the 0–1 representation.

Step 3's promise of per-residue pLDDT is insufficient to reproduce the historical calculation. Retain atom-level confidence, atom masks, the original PDB, and explicitly named aggregation conventions.

### Do not expect bitwise agreement

The archived headers establish the model family. They do not establish the exact deployed checkpoint checksum, numerical precision, kernel implementations, batching, chunk size, or recycling settings.

There is a particularly important recycling trap. In both the [original folding trunk](https://github.com/facebookresearch/esm/blob/v2.0.0/esm/esmfold/v1/trunk.py#L159-L177) and the Transformers implementation:

- An unspecified recycle argument uses the configured maximum of four trunk passes.
- An explicit argument of four results in **five** trunk passes.

Recording simply “four recycles” is ambiguous.

PyTorch also expressly disclaims exact reproducibility across devices and releases, even with identical seeds. [PyTorch reproducibility documentation](https://docs.pytorch.org/docs/2.10/notes/randomness.html).

### My proposed validation gate

I would split this into three separate tests.

**Gate A — Historical analysis reproduction.** No new inference.

Recompute all 1,576 observations against their original reference files using the bundled TM-align executable and historical confidence calculation.

Require exact counts and threshold fractions, and agreement in aggregate means and standard errors to floating-point rounding tolerance, initially \(10^{-8}\). Investigate every discrepancy.

**Gate B — Backend equivalence.** Approximately 100–160 new predictions.

Select a fixed, stratified sample covering all eight families, four conditions, confidence extremes, borderline threshold cases, and the longest sequences. Include difficult cases deliberately.

I would preregister these provisional engineering tolerances.

| Paired comparison | Initial acceptance threshold |
|---|---:|
| Median absolute pLDDT difference | ≤0.5 points |
| 95th percentile absolute pLDDT difference | ≤2 points |
| Median absolute reference TM-score difference | ≤0.002 |
| 95th percentile absolute reference TM-score difference | ≤0.01 |
| Old-versus-new structure TM-score | ≥0.99 for at least 95% |
| Missing or malformed predictions | Zero unexplained |

These are proposed tolerances, not established ESMFold equivalence standards. Calibrate them against repeated inference and controlled precision changes. Examine all outliers and threshold crossings.

The direct comparison between old and new predicted structures is essential. Two different structures can receive nearly identical scores against a third reference.

**Gate C — Manuscript claim preservation.**

Check paired changes in family-by-method means, generated-versus-stored contrasts, uncertainty intervals, threshold fractions, and statistical conclusions.

This gate needs stricter reasoning than Gate B. The existing WW generated-versus-stored TM-score difference is only 0.0070, and the zf-C2H2 difference is 0.0057. A seemingly small systematic backend effect could overwhelm either result.

If the archived and local predictions are to be pooled, I would ultimately refold the 1,272 unique legacy sequences once the small validation succeeds. That is a reasonable expense for establishing a single consistent expanded dataset.

## 4. The larger scientific problem — TM-score normalization

This is the most consequential finding from inspecting the repository.

Reviewer 1 explicitly questions the apparent inconsistency between low TM-scores and low RMSDs. The current plan does nothing to resolve it.

The concern appears in comments 4 and 5 of :codex-file-citation{path="/Users/jdv27/Desktop/julia_work/SA-Protein-Modeling-Study/reviews/PNASNEXUS-2026-01356 - Decision and Reviewer Reports - 2026-11-02.pdf" purpose="source"}.

`run_structure_validation.jl:130–159` deliberately extracts the TM-score normalized by the reference chain length. The reference downloader extracts the entire chain.

Several references contain much more than the domain being predicted.

I ran the bundled arm64 TM-align, version 20220412, against the first generated structure in three families.

| Family | Query length | Reference length | Aligned residues | RMSD | Query-normalized TM | Reference-normalized TM |
|---|---:|---:|---:|---:|---:|---:|
| RRM | 71 | 167 | 71 | 1.38 Å | 0.858 | 0.397 |
| WW | 31 | 153 | 27 | 1.64 Å | 0.580 | 0.160 |
| zf-C2H2 | 23 | 85 | 23 | 0.70 Å | 0.556 | 0.259 |

The mathematical upper bound on reference-normalized TM-score is the number of aligned residues divided by the reference length, because each aligned residue contributes at most one to the numerator. See [Zhang and Skolnick's TM-align definition](https://doi.org/10.1093/nar/gki524).

Even under perfect superposition of every query residue:

| Family | Maximum possible reference-normalized TM |
|---|---:|
| WW | 0.203 |
| RRM | 0.425 |
| zf-C2H2 | 0.271 |

**The manuscript's 0.5 threshold is mathematically unreachable for these generated structures.**

This explains a substantial part of the apparent inconsistency.

There is a second difference. Figure 4 uses ensemble ESMFold statistics. Figure 5 uses the highest-confidence AlphaFold2 prediction in each family, aligned using PyMOL's default outlier rejection, with unaligned reference regions removed. See `render_structure_figure.py:33–86` and the [PyMOL alignment documentation](https://pymol.org/pymol-command-reference/).

Those comparisons answer different questions.

### The normalization changes a substantive result

I recomputed both normalization choices for **all 50 generated and 37 stored Pkinase predictions**.

| Pkinase | SA generation | Stored | SA minus stored |
|---|---:|---:|---:|
| Reference-normalized TM | 0.7070 | 0.6794 | **+0.0276** |
| Query-normalized TM | 0.8927 | 0.8997 | **−0.0071** |

The first row reproduces the existing CSV. The second reverses the direction of the difference.

All 50 generated sequences are 262 residues long. Stored Pkinase sequences range from 235 to 257 residues, averaging 248.4 residues after gap removal. The reference has 334 residues.

This creates a substantial length and coverage confound. The observed reversal demonstrates sensitivity to normalization. It does not by itself establish which ensemble has better structures.

I would make the following changes before the expanded benchmark.

- Define experimentally resolved domain boundaries independently of prediction results, using [PDBe SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/index.html) and Pfam annotations where applicable.
- Establish a consistent rule for selecting among repeated domains.
- Report both TM normalizations, both coverage fractions, aligned length, and RMSD.
- Use domain-normalized comparisons as the primary structural analysis and preserve the legacy calculation as a sensitivity analysis.
- Examine generated-versus-natural length differences explicitly.

I would also revisit the reported ESMFold–AF2 TM-score correlation of 0.999. Shared reference-length constraints can induce very high between-family concordance. Recompute concordance after correcting domain boundaries and examine within-family agreement.

Two additional reference problems surfaced:

- Table S4 in :codex-file-citation{path="/Users/jdv27/Desktop/julia_work/SA-Protein-Modeling-Study/reviews/si-appendix.pdf" purpose="source"} identifies 1FXL as Sex-lethal RRM. [RCSB identifies 1FXL](https://www.rcsb.org/structure/1FXL) as HuD containing two RRM domains.
- The cached `1E4S_A.pdb` contains 36 Cα atoms. The full file contains 720 across [20 NMR conformers](https://www.rcsb.org/structure/1E4S). The current downloader would concatenate matching ATOM records across all models if rebuilding from scratch.

Reference extraction needs its own reproducibility specification.

## 5. Other engineering and statistical problems

### The existing cache can invalidate the validation experiment

`run_structure_validation.jl:184–198` reuses any existing PDB with the expected filename.

A straightforward replacement of `esmfold_predict` followed by a rerun would skip virtually the entire legacy benchmark and appear to reproduce it perfectly.

Use separate immutable prediction directories for historical API outputs and each local backend configuration. Key predictions by cleaned sequence and inference configuration. Key structural scores separately by prediction, reference, alignment executable, and scoring convention.

Never overwrite the archived predictions.

### Keeping the function signature is the wrong integration boundary

Launching Python and loading an approximately 14 GB model for each Julia function call would destroy throughput.

Use a persistent Python inference process or a standalone batch stage. Julia can retain responsibility for experiment manifests, statistical analysis, and figures.

The existing serial loop also contains the rate-limit sleep at line 220. Replacing the prediction function alone leaves that delay intact.

### The statistical records need a better design

The current script independently accumulates successful pLDDT and TM-score values. A failed alignment can silently produce different denominators. Failed pLDDT extraction can even return zero.

Retain one observation per requested sequence with, at minimum:

- Family, method, sequence identifier, originating chain and sample index.
- Original and cleaned sequence hashes and lengths.
- Prediction configuration and PDB identifier.
- Reference identity, domain boundaries, and model number.
- Confidence metrics, both TM-scores, RMSD, aligned length, and coverage.
- Prediction and alignment status, failure reason, and timings.

Deduplicate computational work while retaining the original sampling multiplicity.

### The existing 50 predictions represent only ten SA chains

`code/pfam-families/run_pfam_families.jl:61–94` appends five samples from each chain consecutively. FASTA export preserves that ordering.

The first 50 sequences therefore come from the first ten chains.

Reviewer 1 specifically asks for dependence between samples to be addressed. For the expanded analysis, distribute the structural sample across all 30 chains and use chain-clustered uncertainty estimates. If 60 predictions are affordable, two per chain is a particularly clean design.

There is also a multiple-testing discrepancy. The methods in :codex-file-citation{path="/Users/jdv27/Desktop/julia_work/SA-Protein-Modeling-Study/reviews/main-2.pdf" purpose="source"} state that Benjamini–Hochberg correction was used. `analyze_structure_results.jl:298,337` assigns significance symbols directly from unadjusted Mann–Whitney test results.

The Defensin_beta TM comparison currently has an unadjusted \(p=0.0462\). It fails a conventional BH correction across the eight TM comparisons alone. This warrants revisiting the six-of-eight significance claim.

### The consensus control is not ready to fold

Reviewer 2 requests the consensus-with-noise structural control.

`code/baselines/run_consensus_baseline.jl` generates those sequences but saves only aggregate metrics to `data/consensus_baseline_results.csv`. I found no retained consensus-with-noise FASTA files.

Regenerate and archive those sequences, verify that their sequence-level results reproduce the existing table, and include them in the first new folding experiment.

### AlphaFold2 has an existing identification bug

Keeping new AF2 prediction work manual is reasonable. Existing AF2 analysis still needs correction.

`analyze_af2_results.jl:112–129` uses prefix matching to identify predictions. An identifier ending in `_1` also matches `_10`, `_11`, and so forth.

I also found 37 expected Pkinase stored sequences but only 36 corresponding PDBs in `colabfold_output/PF00069/stored/`. The missing `_2` prediction exists under `data/PF00069/af2_stored/`.

The current prefix matcher could silently substitute `_20`. The saved AF2 TM aggregate agrees with the 36-file calculation, so the archived results and the current rerun behavior need to be reconciled.

### Archiving needs to start immediately

Move step 9 to the beginning.

Record the model repository revision, weight hashes, configuration, tokenizer, package versions, interpreter, inference precision, recycling semantics, chunking, device, batching, and reference provenance from the first test.

For original fair-esm, archive the separate ESM-2 backbone, folding checkpoint, and contact-regression weights identified by its [pretrained model loader](https://github.com/Biohub/esm-archive/blob/main/esm/pretrained.py).

Also address the Julia environment. The local `code/Manifest.toml` records Julia 1.12.5, while `.gitignore` excludes manifests. The bundled TM-align binary is macOS arm64 only. A reproducible archive needs a pinned Julia environment and a portable route to the corresponding alignment executable.

Finally, `run_structure_validation.jl` and `analyze_structure_results.jl` write different versions of the same figure filename and copy figures into `arxiv/figs/`. The revision manuscript uses `pnas/figs/`. Establish one authoritative figure-generation path.

## 6. Scope and recommended execution order

The plan spends too much effort on reproducing every historical fold before establishing feasibility, and too little on the experiment design that determines whether the new folds are informative.

I would reorder it as follows.

| Phase | Work | Decision |
|---|---|---|
| 1 | Freeze archived PDBs, reconstruct individual observations, reproduce historical aggregates | Establish the historical baseline |
| 2 | Test Transformers v1 on CPU and MPS, verify numerical outputs and memory | Establish a working inference backend |
| 3 | Correct reference-domain mapping and evaluate normalization sensitivity using existing structures | Establish the revised scoring protocol |
| 4 | Run 100–160 paired legacy predictions and the throughput benchmarks | Decide whether local hardware is sufficient |
| 5 | Run the eight-family consensus control and a representative expanded-family pilot | Validate the complete reviewer-facing comparison |
| 6 | Execute the expanded benchmark and consistent legacy refold | Produce the final dataset |
| 7 | Regenerate figures and independently verify the archived environment | Prepare the revision archive |

I would time-box the original fair-esm installation investigation to half a day. If Transformers CPU inference works, abandon further dependency archaeology unless the equivalence tests identify a reason to return to it.

I would also reduce the initial end-to-end pilot from 20 complete families to approximately five deliberately diverse families. Expand to 20 after the scoring rules, method inventory, and failure handling are established.

Family selection can remain a separate scientific workstream, but the folding pipeline must accommodate families without suitable experimental references. Record those as attempted families with unavailable structural comparisons. Otherwise the expanded benchmark risks recreating the selection bias the reviewers identified.

## The three changes that matter most

1. **Replace the fair-esm installation assumption with a Transformers ESMFold v1 feasibility test.** Use persistent inference, controlled threading, measured throughput, and an NVIDIA contingency.

2. **Recover the 1,576 archived ESMFold observations before refolding anything.** Validate the new backend on a stratified subset, then refold the 1,272 unique legacy inputs if a unified expanded dataset requires it.

3. **Correct the structural comparison before scaling it.** Full-chain reference normalization makes the 0.5 threshold unreachable in three families and reverses the Pkinase comparison under an alternative normalization. Expanding that analysis unchanged to hundreds of families would reproduce the most serious existing methodological problem at greater expense.
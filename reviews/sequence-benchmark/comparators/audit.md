# Follow-up checks and reproducibility

**Companion to the [comparison memo](README.md) · 22 December 2026**

## Inputs and fits

The [original audit](../audit.md) documents family sampling, grouped partitions, filtering and categorical relabeling. We checked the original manifests and matched each stochastic attention (SA) fit to its original scores and count files by SHA-256. Each added control used the same retained training rows and columns as SA, with ambiguous and missing labels treated as unobserved for scoring. All 2,025 added fits completed, with 150 observations per fit. The [fit log](fits.csv) records checksums, alignment counts and one-based match indices.

The empirical profile hidden Markov model (HMM) used one match state per retained column, position-based sequence weights and the actual training count. With every input column designated as a match, the empirical fit had no observed insertions. The add-one setting smoothed both transition and emission probabilities. Across the 600 primary fits, the empirical and smoothed models left 500,756 and 1,048,537 of 12,171,600 match positions unobserved, respectively. The smoothed model also emitted 617,300 labels at insertion positions. These were counted separately. The aligned match states retained their positions without trimming or padding.

The dependence tree used empirical mutual information, including a separate missing category, to select a maximum-weight spanning tree. It drew each child category from its observed distribution conditional on the parent. Missing labels accounted for 457,782 of the same 12,171,600 positions. The model represents selected associations. Its score cannot tell us whether SA learned specific residue couplings.

## Eligible comparisons

The [original overlap rule](../protocol.md) requires an observation on both sides at 80% or more of the retained columns. The forward search uses every output with a qualifying test comparison for its method. The reverse search uses only held-out domains with qualifying comparisons to both SA and the named control. The first two numeric columns count outputs out of 90,000 per method. The last counts jointly comparable domains out of 6,462.

| Primary comparison | Output to training | Output to test | Test to both methods |
|---|---:|---:|---:|
| SA | 90,000 | 90,000 | Varies by control |
| Dependence tree | 89,465 | 89,307 | 6,378 |
| Empirical profile HMM | 89,312 | 89,162 | 6,383 |
| Smoothed profile HMM | 87,171 | 86,565 | 6,360 |

For every control, 599 primary fits supplied 37,768 eligible test pairs. The remaining fit lacked a test pair and still contributed to proximity. Diversity error averages absolute differences at percentiles 1 through 99 of within-split identities pooled by family. Eligibility requires five completed fits and at least ten test pairs across at least three usable fits. Each method also contributed 81,053 of 81,144 positions to the full comparison of site frequencies. Relative to the tree, SA had higher total variation distance in 112 families, with a median paired difference of +4.85 points [4.03, 5.24].

The [matching check](selection.csv) uses the same one-to-one assignments as the [fit log](fits.csv). Of the 43,693 tree matches in eligible primary families, 20 lacked a valid forward comparison for the tree. Keeping only pairs comparable on both sides gave a median SA advantage of 6.15 points, compared with 6.16 when each method used all its valid outputs. Restricting the reverse search to these families and fits gave 4,278 eligible domains out of 4,303, both before and after selecting the matched outputs.

The 15 supplementary families contributed 2,120 test pairs across 75 fits. Their median SA differences against the tree were +28.28 points in diversity error, +9.94 for output-to-domain identity and +0.07 in the reverse direction. Eleven supplementary families qualified for matching. All supplementary estimates are descriptive.

## Files and replay

The [fold scores](fold_scores.csv) give denominators. The [family scores](family_scores.csv) express total variation, coverage and fractions near training rows on a zero-to-one scale. The [paired file](paired.csv) and [contrast table](contrasts.csv) use SA minus control in percentage points throughout. In those files, `test_nn` starts with the output and `reverse` starts with the held-out domain. Empty contrasts indicate insufficient data. The [selection analysis](selection_summary.csv) was added after examining the depth bands.

Use the original [reproduction steps](../audit.md) in two fresh scratch directories. In the commands below, `work` and `repeat` are those directories. Each must contain the original inputs and native fit records. This run used HMMER 3.4 and the Python environment in the original audit. The driver reuses completed fits in a scratch directory.

```sh
driver=code/analysis/sequence_benchmark
python -B "$driver/additional.py" "$work" --workers 8
python -B "$driver/additional.py" "$repeat" --workers 5
python -B "$driver/additional_scores.py" "$work"
python -B "$driver/additional_check.py" "$work" "$repeat"
python -B "$driver/additional_selection.py" "$work"
python -B "$driver/additional_plot.py"
```

The [independent check](../../../code/analysis/sequence_benchmark/additional_check.py) reconstructed diversity error and both directions of nearest identity from integer counts. It verified all 810 family eligibility decisions, checked the two-point matching limit and compared every count archive across runs. All 2,025 files were byte-identical. A small categorical test checked mutual information, total spanning-tree weight, conditional support and pair counts. Replay used the same random streams. The intervals describe variation between families conditional on these fits.

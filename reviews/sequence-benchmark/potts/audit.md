# Potts benchmark checks and replay

**Internal companion to the [results](README.md) · 22 December 2026**

## Scope and numerical checks

We set the [comparison plan](plan.md) after the consensus and tree results for stochastic attention (SA). We reused the [sampling frame, group splits and retained columns](../audit.md). The model saw the same anonymous categories and missing observations as the other controls. The training weights in the [historical implementation](../../../code/baselines/run_potts_baseline.py) include matching gaps. In the reported identities a missing label never contributes an agreement. At least 80% of retained columns must be observed in both rows.

The [benchmark driver](../../../code/analysis/sequence_benchmark/potts.py) uses the archived row weights and fits the same penalized conditional likelihood in a smaller coordinate system. The intercept and all indicator coefficients have the same quadratic penalty. Any component perpendicular to the training rows leaves the fitted logits unchanged and increases the penalty. We therefore optimize within the span of those rows. The [compiled calculation](../../../code/analysis/sequence_benchmark/potts_counts.cpp) evaluates the symmetrized conditionals using row inner products. The archived numerical settings and random stream are fixed. Each fit has 150 chains with one observation at the end of 500 sweeps. SA uses 30 chains with five observations each.

All 675 fits completed. The optimizer reported success at all 94,400 positions, with at most 44 iterations. We compared the fitted fields and pair coefficients with the original coordinates on three small test tables and six timing folds. On two folds the largest absolute differences exceeded 0.00001. Across all cases the maximum was 0.000102 for fields and 0.000178 for pair coefficients, rounded upward. Changing coordinates can affect when numerical optimization stops. The [short checks](validation.csv) and [one full-length chain per timing fold](trajectories.csv) gave identical final categories under both implementations. These checks cover selected trajectories. They do not establish identical draws for every chain under the original Python code.

## What entered the scores?

The [fit log](fits.csv) contains hashes and one-based output indices for the training-identity matches. The [fold scores](fold_scores.csv) give denominators before family aggregation. Missing labels occupied 449,571 of 12,171,600 primary Potts positions. Of 90,000 Potts outputs, 89,388 could be compared to a training row and 89,127 to a held-out row. All 90,000 SA outputs had both comparisons. The reverse search used the 6,384 of 6,462 primary domains comparable to both methods.

For diversity, 599 primary fits supplied 37,768 test pairs. The remaining fit lacked a qualifying test pair and contributed to proximity. Within each family, we pooled eligible within-fit pairs separately for the held-out rows and each method. The diversity error is the mean absolute distance between their identity percentiles from 1 through 99. Giving each usable fold equal weight instead yielded a median excess error of 20.52 points for SA. Potts had lower error in 97 families under either calculation.

For matching, we paired outputs within folds at a maximum difference of two points in identity to the closest training row. We maximized the number paired and then minimized the total difference. Of 600 primary folds, 57 had at least 75 pairs. Requiring three usable folds and ten eligible test pairs left 4,982 pairs in 50 folds across 12 families. Those families supplied 4,457 test pairs and 645 jointly comparable domains. The 15 supplementary families had no qualifying matched folds.

The [origin counts](origins.csv) distinguish the training example used for initialization from any training row. For SA, initialization includes a perturbation of the selected training representation. Equality here requires identical observed labels and identical missing positions over the retained alignment. We independently checked the final Potts rows against their own starts before discarding the rows. These comparisons cannot establish equality outside the retained columns. The [starting-row comparison](start-check.md) and the breakdown by length are exploratory.

## Timing and reproducibility

A second run reproduced all 675 Potts count files byte for byte with the same random streams. The [independent check](../../../code/analysis/sequence_benchmark/additional_check.py) reconstructed diversity error and both directions of nearest identity from the integer counts, checked the matching tolerance and verified all 270 family eligibility decisions. Reusing the scoring code also reproduced all five earlier tables for the tree and profile models. These checks establish repeatability under the chosen settings. They do not measure sensitivity to new random streams or longer chains.

The archived [timing CSV](../../../code/timing/data/timing_benchmark.csv) contains SA and profile hidden Markov model entries. The [timing script](../../../code/timing/run_timing_benchmark.jl) describes other values as coming from logs or estimates. We kept the historical eight-family timing claims separate from the new measurements.

For each depth and length cell we used the lower median retained width in fold one, with accession as the tie breaker. On an Apple M3 Ultra, each implementation ran with one worker and single-threaded numerical libraries after the parallel jobs finished. We discarded one warm-up per case and timed three repetitions. We included method-specific preparation, fitting, all chains and the final conversion to categorical labels. We excluded startup, compilation, common filtering, file access and scoring. All timed repetitions reproduced the original comparison counts. The [raw repetitions](times.csv) and [paired medians](speed.csv) use seconds. Median preparation and sampling times need not sum to the median total.

To replay the analysis on macOS, use the [original environment and two scratch directories](../comparators/audit.md) with the locked inputs and SA counts. The commands below assume those directories are named by the shell variables `work` and `repeat`. This run used Apple Clang 21.0.0. The numerical driver checks input and source hashes and reuses completed fits within a scratch directory.

```sh
driver=code/analysis/sequence_benchmark
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
clang++ -O3 -std=c++17 -dynamiclib "$driver/potts_counts.cpp" -o "$work/potts_counts.dylib"
cp "$work/potts_counts.dylib" "$repeat/"
python -B "$driver/potts.py" "$work" --workers 20
python -B "$driver/potts.py" "$repeat" --workers 16
python -B "$driver/potts_validate.py" "$work"
python -B "$driver/potts_validate.py" "$work" --full-chain
python -B "$driver/potts_results.py" "$work"
python -B "$driver/potts_results.py" "$work" "$repeat"
python -B "$driver/potts_starts.py" "$work"
julia --project=code --startup-file=no --threads=1 "$driver/potts_timing.jl" "$work" 3
python -B "$driver/potts_timing.py" "$work"
python -B "$driver/potts_plot.py"
```

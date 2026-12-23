# Checks and interpretation of the secondary comparisons

**22 December 2026 · Companion to the [results](README.md) and [analysis decisions](plan.md)**

## Data and scoring

The [frozen snapshot](../reference-2026-12-22/README.md) preserves two runs. All primary results here use the [intact data](../intact/README.md) and the original five partitions. The 15 supplemental families stay separate. The source audit and alphabet exclusions still apply. A column with no training observation never enters fitting. Its test observations still count in whole-interval identity and in the occupancy error. Only assigned match states enter the profile comparisons.

- **Resampling check.** The [original comparison driver](../../../code/analysis/sequence_benchmark/evaluate.jl) paired each directly resampled training row with the reconstruction of its stored representation. We identified each row from its length and complete agreement with a training row. Wherever several training rows were identical, all gave the same comparison. We subtracted the count of shared occupied positions from the reconstructed length to count filled gaps and from the original length to count lost labels. Subtracting agreements from shared positions counted changed labels.
- **Projection check.** We independently reconstructed the centered principal subspace from inner products of the recorded categorical training rows. We compared the full subspace with the number of components recorded in each fit, with and without scaling the centered scores to unit length. For each original gap, we tested only whether the largest reconstructed channel crossed the archived cutoff. We weighted each training row by its actual number of occurrences. Every split reproduced its original paired gap count. This diagnostic measures reconstruction of stored examples. It does not attribute every extra SA position to one operation.
- **Identity and coverage.** A match requires two equal observed labels. Divide matches by the number of positions observed on at least one side. Within a split, a held-out group counts as covered if any member reaches 50% identity to any output. Each family receives one vote in the reported medians. Groups, test positions and individual outputs serve as denominators within a family.
- **Position frequencies.** At columns observed in both sets, total variation is half the sum of absolute differences in observed label frequencies. We averaged over eligible columns across fits. Separately, occupancy error is the root mean squared difference between test and output occupancy fractions, over all original columns across fits. The sum of squared occupancy differences equals the mean within-output overlap plus the mean within-test overlap minus twice the mean cross overlap. Both within-set means include self-pairs. The [independent check](../../../code/analysis/sequence_benchmark/followup_check.py) verified this calculation and total variation directly on the resampling control in all 135 families.
- **Matching.** We maximized the number of one-to-one matches, then minimized total absolute difference in identity to the closest training row. An independent calculation on sorted distances verified the number of matches and minimum cost in all 4,050 comparisons. We kept splits with at least 75 matches. A family needed at least ten natural pairs across at least three qualifying splits. The paired score uses those same splits for both methods. A comparison at equal training similarity need not have equal length or equal gap patterns.
- **Uncertainty.** We resampled families within their original depth and length cells 10,000 times, retaining both sides of each comparison. Intervals give the 2.5th and 97.5th percentiles of the median. We report no intervals for subsets with fewer than ten families, individual bands or the supplement. The uncertainty is conditional on the saved fits and selected population.

## Covariation and timing checks

The [stochastic attention (SA) check](../../../code/analysis/sequence_benchmark/followup_association.jl) recalculates the natural reference correlations independently and requires agreement within one billionth before scoring the model. All fits retain every training-supported column. Only the scoring step selects columns with at least 80% occupancy on each side of the natural split. We use the [same estimator and average product correction](../intact/audit.md) on these positions for every method. The [empirical profile check](../../../code/analysis/sequence_benchmark/followup_profiles.py) compares the same column pairs. Both unshuffled methods must reproduce every within-output, training and test count before their correlations enter the summary.

The nine SA training permutations preserve the locations of missing values and the frequency of every label in every column. Each uses the same test rows. For each permutation number, we average five correlations per family. We then take the median of those nine averages. The [earlier natural check](../intact/reference_summary.csv) instead shuffled held-out observations 99 times. The controls address different questions.

The [timing panel](../../../code/analysis/sequence_benchmark/followup_panel.jl) selects each case by its new training width before reading any elapsed times. It follows the [original timing rule](../potts/plan.md). We include preparation, fitting and the computation of 150 observations per method. Startup, compilation, common filtering, disk access and verification fall outside the measured region. Each method gets its own warm-up per case. Each reported ratio divides the median of three Potts times by the median of three SA times on the same case. The medians of the two individual stages need not sum to the median total.

## Reproduction

Use the [original environment](../intact/audit.md) on macOS. The read-only check below verifies the saved follow-up files. The remaining commands restore the snapshot and recompute the statistical tables. The table writers compare existing results byte for byte. The timing script takes fresh measurements in the restored directory so machine variation cannot overwrite the recorded times.

```sh
driver=code/analysis/sequence_benchmark
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python -B "$driver/followup_check.py"
work=$(mktemp -d)
python -B "$driver/benchmark_snapshot.py" --restore "$work"
data="$work/intact"
python -B "$driver/followup_gaps.py" "$data"
python -B "$driver/followup_projection.py" "$data"
python -B "$driver/followup_scores.py" "$data"
python -B "$driver/followup_check.py" "$data"
python -B "$driver/followup_profiles.py" "$data"
julia --project=code --startup-file=no --threads=22 "$driver/followup_association.jl" "$data"
python -B "$driver/followup_association.py" "$data"
julia --project=code --startup-file=no --threads=1 "$driver/followup_time.jl" "$data"
python -B "$driver/followup_time.py" "$data"
```

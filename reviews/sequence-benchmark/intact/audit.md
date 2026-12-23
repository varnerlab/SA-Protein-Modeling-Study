# Verifying and reproducing the intact-domain comparison

**Companion to the [results](README.md) · 22 December 2026**

## Before using the data

Run the two read-only checks below from the repository root with the [benchmark environment](../audit.md) and Numba 0.60.0. The [first check](../../../code/analysis/sequence_benchmark/intact_check.py) reads the existing archive manifests, rebuilds the expected intervals in memory and compares them with the new FASTA files, ledgers and [checksums](checksums.csv). It verifies the number of training and test residues for every split. The [tests](../../../code/analysis/sequence_benchmark/test_intact.py) check shortened, altered, misordered and duplicate records, cross-split similarity, both identity denominators and the mutual information calculation.

```sh
driver=code/analysis/sequence_benchmark
python -B "$driver/intact_check.py"
python -B "$driver/test_intact.py" -v
```

Use the four FASTA files in [data](data/) for the roles listed in the [results](README.md). The controls repeat a subset of the historical file. Never concatenate them. The [input manifest](data/inputs.csv) maps the one-based row numbers in the [fit records](fits.csv) back to the original seed indices. For historical structures, compare the input sequence hash with the source hash before using a cached result. Historical scripts still read the historical files. A matching row number or name alone cannot verify a prediction.

## What the scores mean

The [plan](plan.md) fixes the two identity rules. We formed pairs within each split and pooled them by family. Diversity error averages absolute differences between the natural and output identity distributions at the 1st through 99th percentiles. Each primary comparison had five completed fits per family and at least ten natural test pairs across at least three usable splits. The [family table](family.csv) includes counts of usable observations. Profile hidden Markov models contribute match states only. Inserted labels are counted separately.

In the [paired file](paired.csv), `previous_union` reuses the earlier fits with intact test rows. Earlier training proximity is blank because those fits used different training populations. The other views use the new fits. The `intact_union` view counts every position occupied by either row. The `intact_shared` view requires shared observations over at least 80% of both lengths. Forward and training means use each method's comparable outputs. Reverse differences use test domains comparable to both methods. Positive values mean that the SA statistic was larger. Bootstrap intervals use 10,000 samples of whole families within the six original depth and length cells, holding fits fixed.

For the [natural reference](reference_family.csv), we selected columns observed in at least 80% of each side of a split, solely for this diagnostic. The [675 splits](reference_folds.csv) included 4 to 20 test rows and 29 to 327 selected columns. We used complete observations for each column pair, adding 1/20 per joint cell and one per marginal label. Average product correction subtracts the product of the two off-diagonal row means divided by their grand mean. We computed Pearson correlations over distinct column pairs before and after correction.

We independently shuffled the observed test labels within each column 99 times, holding gap positions and training rows fixed. Each family statistic averages five split correlations. The shuffled reference takes the median of the corresponding 99 averages. The counts above the shuffle percentiles are descriptive. Shared ancestry, small test sets and the deposited alignment limit interpretation.

## Replay

Use a fresh directory and the original count directory from the [earlier benchmark](../potts/audit.md). Set `previous` to that earlier directory. The [data check](../../../code/analysis/sequence_benchmark/intact.py) and [natural reference](../../../code/analysis/sequence_benchmark/intact_reference.py) can also run without earlier counts. The commands below compare against saved results. The data and table writers refuse to replace files that differ.

```sh
driver=code/analysis/sequence_benchmark
work=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
python -B "$driver/intact.py" --scratch "$work"
julia --project=code --startup-file=no --threads=10 "$driver/intact_run.jl" "$work"
python -B "$driver/intact_run.py" "$work" --workers 12
python -B "$driver/intact_score.py" "$work" "${previous:?Set previous to the original count directory}"
python -B "$driver/intact_occupancy.py" "$work"
python -B "$driver/intact_reference.py" "$work"
```

The [Julia driver](../../../code/analysis/sequence_benchmark/intact_run.jl) reuses the archived comparisons with the new training mask. The [other controls](../../../code/analysis/sequence_benchmark/intact_run.py) use the same mask. The temporary compiled calculation accommodates the largest supported width of 603 columns. Every input table uses the original site-specific category permutations. The analysis retains no newly sampled sequences or model parameters.

Two runs with the same random streams reproduced the count hashes, [comparison tables](summary.csv) and natural reference tables. All ten methods reproduced the earlier pair counts in the 43 splits with unchanged inputs. A further Julia pass recorded [occupancy](support.csv) by training frequency after the length discrepancy appeared. Its counts matched the saved comparisons. These checks measure reproducibility under the chosen settings. They do not measure variability across new random streams.

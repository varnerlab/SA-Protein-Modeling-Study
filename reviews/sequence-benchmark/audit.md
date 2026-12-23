# Sampling, checks and reproducibility

**22 December 2026 · Companion to the [results memo](README.md)**

## Sampling frame

The local [Pfam 36.0 census](../../code/pfam-census/data/pfam_family_sizes.csv) and the compressed seed archive agreed on the raw seed counts of all 20,795 families. There were 9,888 below 20 seed rows, 4,590 at 20–50, 3,081 at 51–100 and 3,236 above 100. Counts describe aligned intervals. The [frame](frame.csv) records the first exclusion for each family. Length and gap statistics are blank for families excluded before parsing the aligned rows.

| Step in the order applied | Count |
|---|---:|
| Historical families set aside | 8 |
| Outside the two seed-depth bands among remaining families | 13,122 |
| Fewer than two specified model-organism tags | 5,756 |
| Outside the annotation scope | 294 |
| Outside the median length bounds | 189 |
| Candidates entering the draw | 1,426 |

The [tag and annotation rules](../../code/analysis/sequence_benchmark/census.py) were design choices made after inspecting the archive metadata. The text filter screens names, descriptions and Pfam comments, including labels related to pathogens, immunity and several specialized protein classes. It can exclude a family because its annotation mentions another protein. No family scores informed those choices. The sample is deliberately balanced and restricted. It does not represent Pfam in proportion to its natural frequencies.

Of the 106 families with 20–50 seed rows and a recorded full count of 50 or fewer, 105 lacked two model-organism tags and one failed the length rule. Six other families in this seed band lacked a full count. All 120 primary families have recorded full counts. Full alignments include related and repeated entries and are only a proxy for how many homologs are known.

The [draw log](screening.csv) accounts for the candidates. Among them, 1,261 fell beyond the quotas, 29 shared a clan already represented, one overlapped the historical data, and 135 entered the [cohort](cohort.csv). Of these, 120 filled the six balanced cells. The remaining 15 are annotation supplements. The 80 primary families above 80 residues refer to median ungapped domain length. Training width exceeded 80 columns in 405 of the 600 primary fits.

## Which data entered each comparison?

The [partition manifest](partitions.csv) assigns 6,462 primary and 557 supplementary domains to five partitions within family. Links connect intervals from the same accession, identical ungapped sequences and pairs with at least 80% identity across standard residues covering at least 80% of each interval. Connected groups stay together. No accepted source accession or exact domain appears across families, and no qualifying link crosses a test boundary. This rule allows more distant relatives across the split. All rows inherit their original Pfam alignment.

The [fit log](fits.csv) includes training indices, retained columns, chain starts and settings for stochastic attention (SA). All 675 fits completed. Before filtering, primary training sets ranged from 16 to 80 rows. The 30% row gap limit excluded 57 training-row occurrences across the 600 primary fits, leaving 14 to 80 per fit. In 220 fits the number of training rows was below 30 and starts repeated. All methods used the same training data within a fit.

- **Diversity.** Within each fit, use distinct row pairs and retain duplicate observations. Of 39,450 primary test pairs, 37,768 passed the overlap rule. The fifth DMAP_binding split had no qualifying test pairs among its four withheld rows. That split contributes to nearest-neighbor comparisons and drops out of both diversity distributions. Each family passed the primary rule. Requiring 30 pairs left 117 families and a median additional SA error of 12.46 points. Averaging the available split-specific errors within family gave 12.06 points. Omitting one sampling cell at a time gave 11.08 to 13.20 points.
- **Matching.** The [match record](matches.csv) gives one-based output identifiers and distances. The assignment maximizes the number of pairs and minimizes total identity difference, with a row-order tie breaker. Of 585 accepted two-point splits, 584 also contributed to the matched diversity distributions. The [directional check](direction.csv) compares the same outputs in both search directions. Its one-point analysis and the reverse search are [exploratory](follow-up.md).
- **Near copies.** Of 90,000 primary SA outputs, 11,043 exceeded 80% identity to a training row, 1,549 exceeded 90% and 476 differed by at most two substitutions on the compared positions. Consensus with noise gave 9,479, 1,527 and 315 respectively. Both sets had 90,000 qualifying nearest-training comparisons. The 80% overlap rule allows uncovered positions. The substitution count cannot establish exact whole-domain equality.
- **Coverage and frequencies.** The 5,985 primary groups include repeated intervals linked by source. A group with no qualifying comparison is uncovered. The [fold scores](fold_scores.csv) also give total variation distance, half the sum of absolute frequency differences across labels per site, averaged over sites observed on both sides. The [family table](family_scores.csv) weights these distances by observed site count across fits. Coverage and frequency estimates for small test sets can be noisy.

## Subgroup checks

Both columns show SA minus consensus with noise. A positive difference means higher diversity error or higher identity to the closest withheld domain, respectively. All entries are medians of paired family differences in percentage points. The annotation rows overlap the other rows.

| Subset | Families | Diversity error difference | Nearest identity difference |
|---|---:|---:|---:|
| Primary, at least 30% raw alignment gaps | 37 | 13.56 | 3.86 |
| Unknown-function label in either panel | 9 | 10.06 | 2.45 |
| Transmembrane label in either panel | 16 | 10.98 | 2.29 |
| Disorder label in either panel | 1 | 7.42 | 1.60 |
| Supplement alone | 15 | 10.08 | 1.60 |

Unknown-function and membrane labels use the recorded Pfam name or description. The disorder flag also uses the entry type. Only one eligible disorder example was available. The table cannot characterize disordered proteins as a class.

## Files and conventions

The [protocol](protocol.md) records the primary endpoint and eligibility rules. In the [paired file](paired.csv) and [contrast table](contrasts.csv), a positive `error_advantage` means smaller SA error, calculated as consensus error minus SA error. The figure and prose reverse that sign to show additional SA error. The total variation and equal-fold error contrasts also use consensus minus SA. Identity and coverage contrasts use SA minus consensus. Distances and differences in these summaries are in percentage points. In the [method table](method_summary.csv), coverage, near-copy fractions and total variation are fractions on a zero-to-one scale.

The 95% intervals use 10,000 paired family resamples within the six sampling cells, retaining each cell's eligible count. The seed was 20261222. These intervals reflect between-family variability under this sampling design. They condition on the alignments, partitioning, label assignment, fixed settings and random streams. They do not estimate variability over repeated fits. [Percentile data](percentiles.csv) preserve the distributions underlying each diversity error.

## Reproduce from the repository root

The [driver](../../code/analysis/sequence_benchmark/evaluate.jl) uses the original Julia functions and hash-checked blocks from the archived scripts. It applies the existing settings to site-specific categorical data. Empirical column draws sample observed labels separately at each site. Both resampling controls select the same training rows. The driver writes comparison counts and fit summaries. No generated protein sequences are exported.

Use the pinned Julia project in [Manifest.toml](../../code/Manifest.toml) and the local Pfam seed archive. This run used Julia 1.13.5 with single-threaded BLAS per fit, Python 3.12.13, NumPy 1.26.4, SciPy 1.13.1, Biopython 1.85 and Matplotlib 3.9.2. Run in a fresh scratch directory to avoid reusing earlier fits. The following commands rebuild the benchmark. The seed archive itself is excluded from version control.

```sh
work=$(mktemp -d)
driver=code/analysis/sequence_benchmark
python -B "$driver/census.py"
python -B "$driver/cohort.py"
python -B "$driver/prepare.py" "$work/inputs"
julia --project=code --startup-file=no --threads=8 "$driver/evaluate.jl" "$work"
python -B "$driver/score.py" "$work"
python -B "$driver/reverse.py" "$work"
python -B "$driver/summarize.py"
python -B "$driver/plot.py"
python -B "$driver/verify.py" "$work"
```

The [independent check](../../code/analysis/sequence_benchmark/verify.py) reread the Stockholm alignments in Biopython, checked the categorical relabeling, recomputed filtering and verified the natural comparisons. It reconstructed the full and two-point matched diversity errors and nearest-neighbor summaries from integer counts. A rerun with five Julia threads reproduced the eight-thread run's 2,025 per-fit files byte for byte. This validates deterministic replay under the same software and random streams. A separate experiment would be needed to assess sensitivity to different streams.

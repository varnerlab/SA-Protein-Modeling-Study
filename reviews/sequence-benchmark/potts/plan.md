# Potts comparison plan

**22 December 2026 · Specified after the earlier controls and a fitting cost check, before scoring Potts**

Use the [locked cohort and splits](../protocol.md), unchanged training masks and anonymous categories for all 600 primary and 75 supplementary fits. Retain failures and report the number of successful fits. Use only the fixed benchmark inputs. Save aggregate comparisons and timing, with no fitted model or output strings.

## Fidelity

Apply the statistical settings of the [archived baseline](../../../code/baselines/run_potts_baseline.py) to the training rows. Preserve its weighting, regularization, symmetrization, 150 independent chain starts drawn with replacement, 500 sweeps and seed 42. Its training weights count matching missing categories. All scoring follows the benchmark rule that missing categories never contribute a match. Check numerical agreement with the archived calculation on small tables and selected real benchmark splits. Record optimizer failures and departures from the archival implementation.

Use the [same comparisons as for the tree](../comparators/plan.md). Report SA minus Potts, with positive diversity error favoring Potts and positive nearest identity favoring stochastic attention (SA). Keep both search directions, the training match within two percentage points, the minimum of 75 matches per split, family eligibility rules and 10,000 stratified family bootstrap samples. Report both depth bands, coverage, site frequencies and proximity to training examples. Count outputs above 90% identity to training examples and show how often Potts retains its starting row. Separate training similarity from similarity to withheld domains.

## Time

Use a separate serial timing panel. Within each of the six primary depth and length groups, order families by the retained width of fold one, breaking ties by accession. Select the tenth of twenty and time that fold. Use a warm-up and three single-worker repetitions for each method, with single-threaded numerical libraries. Start from the same retained categorical training matrix. Include method-specific preparation, fitting and computation of all 150 outputs. Exclude common filtering, startup, compilation, disk I/O and scoring. Report the median wall time per method per fit and paired ratios, alongside retained widths and training sizes. Verify that timing reproduces the scored counts. Treat speed as implementation-specific. Keep the original eight-family timings separate.

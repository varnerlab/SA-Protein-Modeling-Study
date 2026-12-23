# Does stochastic attention capture more family diversity than consensus with noise?

**Proposed eight-family comparison · Internal planning note**

At the same similarity to the stored sequences, which method better reproduces how much members of the family differ from one another? The [archive audit](README.md) found that stochastic attention (SA) outputs were more alike than the stored sequences in all eight families. The simpler control might do just as well. This first comparison uses the original training data and needs no new structure predictions.

## First, repair the comparison in Table S16

1. Reuse the 150 archived SA generation outputs per family. Recover the corresponding individual consensus-with-noise outputs or replay the original control in a separate directory. The [script](../../code/baselines/run_consensus_baseline.jl) writes only [summary scores](../../code/baselines/data/consensus_baseline_results.csv). Save the original vectors, final outputs, identifiers and run settings. Verify the historical summaries before changing any scoring rule. Label a replay that fails this check as a new comparison and report the discrepancy.
2. Score both methods on final sequences. For novelty, project both back into the same family principal component space. Table S16 used the control's vector before decoding and SA's vector after reprojecting the final sequence. Recalculate pooled composition divergence, nearest stored identity and the stored identity range under the same conventions. Exclude self-matches within the stored set. Report novelty continuously.
3. Document the control's noise convention. Lines 130–139 of the script use a whole-vector distance as the standard deviation of each component. The root mean square length of the resulting perturbation equals that distance times the square root of the dimension. The historical run alone cannot establish an advantage over all noise levels.

## Then test diversity at comparable distances

Under the historical gap rule, mean identity to the nearest stored sequence was higher for SA in seven families. For WW it was 56.2% for SA and 43.7% for the control. Those means motivate matching. Individual records are needed to establish how much the two distributions overlap.

- **Use common coordinates.** Count identity only where both sequences have standard residues. Require these positions to cover at least 80% of the original alignment. Report all exclusions, exact repeats and matches above 90% identity. Keep duplicates in the analysis.
- **Compare like with like.** Within each family, pair SA and control outputs by identity to their closest stored sequence. Allow a difference of at most two percentage points. Maximize the number of pairs without reuse, then minimize the total absolute difference. Break ties by archived order. Show the full and matched distributions, the numbers retained and the remaining imbalance. A comparison retaining fewer than half of either set is exploratory only.
- **Choose one primary measure.** Compute the distribution of identities between distinct rows within each matched set and within the stored family. Compare each method with the stored distribution by averaging the absolute gaps between corresponding percentiles 1 through 99. Give the two errors in percentage points. Subtract SA's error from the control's error. Positive values favor SA. For example, errors of 11 points for the control and 7 for SA give SA a 4-point advantage.
- **Check what the score misses.** Show the same result before matching. Compare residue frequencies at individual positions and report corrected covariation as secondary checks. A method can reproduce the spread of identities while putting variation at the wrong positions.

## Decide whether to expand

Report one row per family and give families equal weight. For uncertainty, resample SA's 30 whole chains and the control's independent draws separately within each family. Repeat matching and scoring in every resample. Show how often overlap is inadequate. Individual pairwise identities share sequences and cannot count as independent replicates.

I would fund a held-out pilot only if at least six families retain adequate overlap, the median advantage among those families is at least two percentage points, and the median stays positive when any one family is omitted. Check that the direction survives tighter matching and that positional comparisons tell a consistent story. These are proposed spending criteria, chosen before rescoring the control. They have no established biological significance.

If overlap is poor, the distance-matched question remains unresolved. If the advantage is small or inconsistent, pause expansion and reassess the paper's contribution. A favorable result warrants a test on independently selected families with natural sequences held out before fitting. It cannot establish generalization, structure or function on its own.

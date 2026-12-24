# Scope of the structural comparison, fixed before scoring

Recorded 24 December 2026 at commit `e164ac1`, before any structural score exists. The pilot
of 438 observations has been folded and accepted, and its confidence values have not been
read. Nothing in this document was chosen with knowledge of how the methods compare.

The purpose of fixing the scope now is that the allocation and the reporting set must not
depend on the result. What follows is reported whichever way it falls.

## The allocation

The reduced allocation: the first observation from each of the 30 stochastic attention chains
per split, the first 30 consensus observations per split, and every eligible intact held-out
natural domain, counted once across splits. All 46 families, all five splits, 45 experimental
entries.

The choice was made on throughput against the 17 January commitment in the extension request,
and on the structure of the uncertainty calculation. The 95% interval comes from 10,000
resamples of experimental entries, of which there are 45 under either allocation, and the
plan treats repeated observations from one chain as correlated rather than as independent
replicates. A second observation per chain therefore does not enter the interval. It would
steady each family's mean for roughly twice the computing time.

The full allocation remains available as an extension, since the reduced set is a strict
subset of it. If the panel completes with time in hand, observation four from each chain may
be added without recomputing anything. That extension is permitted only on schedule grounds
and only before scores are read for the families concerned.

## What will be reported, whichever way it falls

The stochastic attention minus consensus contrast is the primary comparison, reported first.
Both natural comparisons are reported as context. All are reported if the panel completes,
including a result that favours consensus, a result that favours neither, and a result whose
interval spans zero.

The reporting set is the one in `comparison.md`, lines 9 to 26, adopted here by reference:
template modeling score normalised by observed reference-domain length as primary, predicted
length as secondary, both coverage fractions, aligned length, root-mean-square deviation and
mean alpha-carbon confidence; per-family distributions, medians, quartiles, extremes and
denominators; length, alignment depth, gap fraction and reference availability shown
alongside; the 95% percentile interval with both 8A3D families carried together and the
estimate repeated with that entry removed; exact length matches reported separately; identity
matching without replacement at two percentage points, with unmatched counts and omitted
families reported.

No family may be substituted after scores are seen. No score may be replaced or set to zero.
Failures stay in the inventory with their reasons, one documented technical retry is allowed
under identical settings, and the original failure count survives a successful retry.

## The computing window and the stopping rule

Folding runs on one machine at eight threads, shared with the user's other work. The window
closes on 17 January, the date given to the editor for the structural comparison.

If the panel has not completed by 17 January, it stops there. The complete five-split
comparison is then reported for the families that finished, separately from an available-case
summary covering the rest, with both denominators stated. Coverage is reported as achieved,
not as planned. Interpretation narrows to match what was measured. The panel is not extended
past the window to reach a preferred coverage, and families are not dropped to raise it.

## The eight-family control

The consensus control on the original eight families, which Reviewer 2 asked for, is run as a
separate retrospective comparison of about 1,500 predictions. Both methods and both natural
control sets are folded together on the local implementation, because the historical
implementation failed its agreement criterion and pooling archived with new predictions would
confound method with implementation. Its natural controls come from training rows and its
consensus records are reconstructions, so it is reported as a retrospective check and not as
part of the 46-family panel. The AlphaFold2 component of the historical result is not
reproduced and that is stated.

## What is excluded, and why

The twelve sensitivity families carrying nonstandard seed letters are excluded from this
revision, including the three refits they need. The 46 panel families contain no nonstandard
residue in any folded sequence. The exclusion is recorded here so that it cannot later be
presented as a finding.

The editor's request for experimental validation is not answered by this comparison at any
allocation. Reviewer 1 allows reduced claims alongside a stronger computational benchmark,
and that is the route taken. The predictive claim about fitness is addressed in the
manuscript, not here.

## Blinding

Confidence values written to `observations.csv` have not been read, and the folding logs ran
with `--blind`. Scores are computed only after this document is committed. The acceptance
check of the scoring implementation returns technical pass or fail and no quality comparison.

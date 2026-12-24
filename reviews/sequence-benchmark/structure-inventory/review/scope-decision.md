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
and on the structure of the uncertainty calculation. The 95% interval resamples experimental
entries, of which there are 45 under either allocation, so a second observation per chain
creates no additional resampling unit, and the plan treats repeated observations from one
chain as correlated rather than as independent replicates.

A correction to the reasoning first recorded here. An earlier version of this section said a
second observation per chain "does not enter the interval". That is false. Additional
observations change each family's mean, which changes the median contrast and therefore the
resampled interval. What they do not do is add an independent experimental entry. The
defensible statement is narrower: the extra observations would refine the family means at
roughly twice the computing cost, without widening the evidential base, and the schedule does
not justify that trade.

The full allocation is not taken up in this revision. An earlier version of this section held
it open as a schedule-dependent extension, which was a mistake: deciding later whether to
extend, once part of the panel had been scored, would let results from one family bear on the
coverage given to another. The reduced allocation is the allocation. Any future extension is
a separate study with its own record, and it would need consensus draws 31 to 60 as well as
the fourth chain observation, not the fourth observation alone.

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

Folding runs on one machine at eight threads, shared with the user's other work. Budget 120
active inference hours for the remaining 16,160 distinct predictions, and reserve 156 to
absorb contention, restarts, retries and downtime.

**The cutoff is 23:59 America/New_York on 17 January 2027**, the date given to the editor.
Folding stops then whatever its state. The cutoff is stated with a time zone because a date
alone is not a stopping rule.

An earlier version of this section said the comparison would be reported "if the panel
completes" and then promised partial reporting without saying what that reporting contains.
That left the contents of a partial report to be chosen after the shortfall was known, which
is the discretion this document exists to remove. The rule is therefore fixed here.

A family is **complete** when every one of its five splits holds its full attention,
consensus and natural complement. A contrast is **estimable** for a family when both of its
groups are complete in at least one split.

At the cutoff, every estimable prespecified contrast is reported. That obligation does not
depend on how much of the panel finished, nor on the direction of any result. The primary
analysis is restricted to complete families. Families that are estimable but incomplete are
reported in a separate available-case summary, with the number of splits contributing stated
for each. Both analyses carry their own denominators: families attempted, families complete,
families estimable, and observations folded against observations planned.

Within a family, split differences are averaged over the splits that are complete for that
family, with each contributing split weighted equally, and the number of splits averaged is
reported beside the estimate. Partial splits do not contribute. The resampling unit remains
the experimental entry, and entries whose families are all incomplete are excluded from the
interval and counted in the report.

The panel is not extended past the cutoff to reach a preferred coverage, and families are not
dropped to raise it. Folding order is fixed in advance by a recorded seed, so which families
complete is determined before any score is seen, not by anything observed during the run.

## The eight-family control

The consensus control on the original eight families, which Reviewer 2 asked for, is run as a
separate retrospective comparison under the existing `all_chains_60` scenario in
`control_budget.py`: draws one and four from each of the 30 chains, the first 60 consensus
draws, and both natural control sets. That is 1,712 observations and 1,498 distinct
predictions, budgeted at 6.3 hours. Its reporting and failure rules are frozen separately
from the panel's. Both methods and both natural
control sets are folded together on the local implementation, because the historical
implementation failed its agreement criterion and pooling archived with new predictions would
confound method with implementation. Its natural controls come from training rows and its
consensus records are reconstructions, so it is reported as a retrospective check and not as
part of the 46-family panel. The AlphaFold2 component of the historical result is not
reproduced and that is stated.

## What is excluded, and why

The twelve sensitivity families are excluded from this revision. They are excluded for four
different reasons, and an earlier version of this section wrongly attributed all twelve to
nonstandard seed letters. The reasons are: nonstandard seed rows in PF08806, PF10182 and
PF18635; a reference sharing an accession with a seed row in PF04119, PF05023 and PF09447;
reported global resolution beyond the review's 3.5 angstrom cutoff in PF01442, PF03172 and
PF06448; and no corroboration for the reference accession in the original full alignment for
PF00686, PF02840 and PF13851.

Only the first three need refitting, and that refit is not done. The 46 panel families
contain no nonstandard residue in any folded sequence. This exclusion supersedes the
instruction in `comparison.md` line 15 to report sensitivity families separately by reason:
for this revision they are not reported at all. The exclusion is recorded here so that it
cannot later be presented as a finding.

The editor's request for experimental validation is not answered by this comparison at any
allocation. Reviewer 1 allows reduced claims alongside a stronger computational benchmark,
and that is the route taken. The predictive claim about fitness is addressed in the
manuscript, not here.

## Blinding

Confidence values written to `observations.csv` have not been read, and the folding logs ran
with `--blind`. Scores are computed only after this document is committed. The acceptance
check of the scoring implementation returns technical pass or fail and no quality comparison.

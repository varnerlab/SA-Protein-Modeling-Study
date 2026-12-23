# What the SA results tell us

**23 December 2026 · Guide to the revision**

**I recommend keeping the submitted method and leading with the 120-family sequence results.** The new question for the paper is how well stochastic attention (SA) captures the variation in a family when we fit it to a small sample. The existing evidence gives us a useful answer, with a tradeoff.

## 1. Does SA reproduce the distribution?

Think of a protein domain as a string of letters, each representing an amino acid. Related domains form a family. We set some strings aside before fitting and used them to evaluate SA and a simpler model called consensus with noise.

Imagine that the observations we set aside were the numbers 0, 10 and 20.

| Sample | Average distance to the nearest observation | Three pairwise distances |
|---|---:|---|
| Observations | 0 | 10, 10, 20 |
| A draws 0, 0, 0 | 0 | 0, 0, 0 |
| B draws 1, 11, 21 | 1 | 10, 10, 20 |

Sample A gets a perfect nearest-neighbor score by concentrating on a single observation. Sample B reproduces the spread exactly. This example illustrates why the two measures can disagree. In the study we compared the fraction of matching letters at corresponding positions.

Using the original filter and scoring against complete domains, SA had higher average similarity to the nearest withheld example in **115 of 120 families**. Consensus with noise matched the distribution of pairwise similarities better in **all 120**. [The results persisted when we excluded the seven families with nonstandard letters.](sequence-benchmark/length-check/README.md)

## 2. What do we know about shape?

The [original eight-family study](evidence-audit/controls/README.md) compared computer predictions of three-dimensional shapes with experimentally measured reference structures. Filtering had shortened 162 of 376 natural comparison sequences. The remaining 214 were complete, but the model had seen them during fitting. That limits what we can say about performance on unseen examples.

The [new benchmark archive](sequence-benchmark/reference-2026-12-22/README.md) kept counts of matching letters. Knowing how many letters two strings share cannot recover the strings. That is why the sequence results can be checked while the proposed new shape comparison remains open. The 46 families in the [plan](sequence-benchmark/structure-inventory/review/README.md) are candidates. The 292-prediction pilot has not run.

## 3. What was measured in the lab?

The [published experiments](evidence-audit/README.md#what-the-assays-support) tested individual letter changes in reference proteins. They leave open whether a complete SA output folds or performs the intended function. Even a successful prediction pilot would leave that question open.

## What to tell the reviewers

Lead with the difference between nearest-neighbor similarity and diversity. Keep the eight-family shape comparisons as supporting evidence and identify which controls were shortened. State explicitly that the complete outputs lack experimental validation. [Reviewer 1 allowed narrower claims](codex-rebuild-plan-review-3.md), though the editor may still want more evidence.

# Intact intervals and the effect of column filtering

**22 December 2026 · Exploratory follow-up specified after the [integrity audit](../integrity/README.md) and before scoring the new fits**

## Which rows enter?

Use the original Pfam seed intervals. Strip alignment gaps only, verify coordinates and sequence hashes, and preserve the original family, row and fold identifiers. Set aside whole rows with symbols outside the 20 standard labels on both sides of every split. Retain the separate Pfam full archive coverage flag. Repeat the summary on primary families whose entire original seed sample had standard labels and full corroboration. Preserve the historical eight families separately and flag every archived structural input that differs from its source.

## What changes in the benchmark?

Keep the [original panels and partitions](../protocol.md). Use every eligible training row and every column observed in at least one such row. Keep the entire held-out interval for scoring, including positions unobserved in training. Record these positions separately. Check for overlap across splits using the original grouping rule. Never pad, impute or truncate a natural interval.

Rerun the ten existing statistical comparisons on the site-specific categorical labels. Keep the numerical settings fixed. Record output occupancy because a method that fills every training column can be much longer than an individual domain. For the two profile hidden Markov models, score aligned match states and record insertions separately. Keep only aggregate results and pair counts from model runs.

## What do we compare?

Use the percentage of agreement over the union of observed positions in each aligned pair. A label opposite a gap contributes to the denominator only. A double gap contributes nothing. This accounts for the entire test interval even when the fit cannot represent a position. Also measure agreement on shared positions when they cover at least 80% of each row's observed length. Record comparison losses under this second rule. Compare the previous fits under the union rule on the same intact reference rows to separate the effect of refitting from changes to scoring. Earlier fits can include rows now set aside.

For each family, pool within-split pairs across splits with usable test and output pairs. Require five fits and at least ten test pairs across at least three such splits. Measure diversity error as the mean absolute difference in identity percentiles 1 through 99. Report nearest identity in both directions and proximity to training separately. Use paired differences of stochastic attention (SA) minus each control. Summarize primary families with the median and 10,000 bootstrap resamples of families within the original six cells. Keep the supplement separate.

## Can we measure covariation?

First check whether natural training and held-out rows reproduce the same associations. Compare mutual information before and after average product correction against within-column permutations that preserve gap locations and label counts. Report the size and direction of the difference across families. This exploratory diagnostic cannot establish structural contacts or function.

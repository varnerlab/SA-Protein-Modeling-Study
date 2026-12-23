# Does proximity run in both directions?

**Exploratory follow-up · Added after seeing the full and matched results**

The planned nearest-neighbor analysis starts with each output and finds its closest withheld domain. A concentrated set of outputs could score well by staying close to the same few domains. Reverse the search to ask whether each withheld domain has a close output. Keep the original family and fold assignments, training-distance matches, identity definition and 80% overlap rule.

For each held-out domain, compare the maximum identity to the stochastic attention (SA) set with the maximum identity to the consensus-with-noise set. Keep only targets comparable to both methods and report their counts. Give each retained domain one vote within family. In the matched analysis use exactly the same number of outputs from each method in a split and retain the same eligible families as in the primary matched comparison.

As a stricter training-distance sensitivity, require at least 75 matches within one percentage point and repeat the matched comparison, including both directions of the nearest-neighbor analysis. Report how many families still qualify. Use the same family bootstrap as in the plan. These checks are descriptive and do not establish that a nearer sequence has any particular function.

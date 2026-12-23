# What changes between the initial and final Potts states?

**Exploratory analysis added after seeing the training identities and limited matching support**

Use each Potts chain's own starting row as its paired reference. Keep all repeats, the original held-out folds, the original overlap rule and the original diversity calculation. For output-to-test identity, use the chains with a valid comparison at both times. For the reverse search, use domains with a valid comparison to both sets. Compare error in the distribution of within-set identities on splits usable at both times. Report final minus initial values and counts. Describe results by the three original length bands, since the observed frequency of close training matches differed across these bands.

The starting rows amount to sampling training examples with replacement. The comparison measures how much the reported metrics changed by the end of the fixed run. It cannot diagnose convergence or separate the influence of initialization from that of the fitted model.

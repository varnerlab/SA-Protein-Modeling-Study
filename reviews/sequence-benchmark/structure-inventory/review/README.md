# Which families can support the structural comparison?

**22 December 2026 · Reference decisions and computing estimate**

**Keep the sequence benchmark at 120 families. I recommend 46 families for the main structural comparison and 12 for separate sensitivity analyses.** These are proposed analysis groups, chosen from metadata before new prediction scores. The [initial inventory](../README.md) established coverage for 79 families. Two had unusually short mapped domains. We have now reviewed all 77 remaining candidates against the deposited records and the original Pfam release.

| Disposition | Originally routine | Originally flagged | Total |
|---|---:|---:|---:|
| Main structural comparison | 43 | 3 | 46 |
| Separate sensitivity analyses | 5 | 7 | 12 |
| Sequence comparison only | 16 | 3 | 19 |
| **Total reviewed in range** | **64** | **13** | **77** |

The [decision table](decisions.csv) accounts for all 120 families. The 19 set aside here join the 43 families already outside the working range or lacking a suitable reference. The 46 main families represent 45 experimental entries. Eighteen have 20–50 seed rows. Twenty-eight have median seed lengths above 80 residues, including 13 above 160.

## Why the list changed

All 79 coverage passes had consistent chain identifiers, observed residue numbering and missing-position counts across the [deposited headers](headers.csv) and [coordinate checks](../intervals.csv). **I used two additional conservative rules** to keep reference provenance clear. Seven of the 77 had different source identifiers in the deposition and the current SIFTS mapping. Another 12 had a reported modification, engineered difference, conflict or other discrepancy within the mapped interval. I left both groups out of the proposed structural comparison. These flags do not establish corruption or invalidate the deposited structures. The underlying seed intervals remain in the sequence analysis.

The [release check](overlap.csv) compared the observed positions of each reference with intervals for its source accession in Pfam 36.0. Across 79 candidates, including repeated domains, 79 of 85 intervals met the 80% overlap rule. Five lacked an accession match and one had limited overlap. The latter was PF04086, already set aside for length. All 46 main families passed this additional check.

## How the 13 flagged cases were resolved

| Families | Decision |
|---|---|
| PF01394 | Main. Average the five mapped intervals within each prediction. |
| PF01776, PF01780 | Main. Keep the two family results and resample their shared entry [8A3D](https://www.rcsb.org/structure/8A3D) as one unit. |
| PF04119, PF05023, PF09447 | Sensitivity only. Each reference shares an accession with a seed row. Exclude that row as a natural control and keep the comparison separate because the source can occur in training. |
| PF01442, PF03172, PF06448 | Sensitivity only. Reported global resolutions were 4.0, 3.52 and 5.4 angstroms. The 3.5-angstrom cutoff is a review choice. Global resolution alone does not measure local quality. |
| PF08806 | Sensitivity only. Exclude nonstandard seed rows. [2A4H](https://www.rcsb.org/structure/2A4H) has 20 conformers and no representative identified in its header. Use model 1 by convention. For [2L9Q](https://www.rcsb.org/structure/2L9Q) in PF04119, the depositor selected model 1. |
| PF01554, PF02026, PF09649 | Sequence only. Each has an engineered difference inside the mapped interval. This takes precedence over the repeat or resolution flag. |

The five additional sensitivity families came from the routine group. PF10182 and PF18635 had nonstandard seed rows. PF00686, PF02840 and PF13851 lacked corroboration for the reference accession in the original full alignment. Report these groups separately so that any change in the comparison is interpretable.

## What would it cost?

The [workload estimate](budget.csv) covers one local ESMFold implementation with eight CPU threads and one prediction at a time. The main comparison uses complete eligible natural domains, stochastic attention (SA) and consensus with noise in the same splits. The [comparison plan](comparison.md) fixes how repeats, missing references, shared sources and failures enter the analysis.

| Alternative | Estimated calls | Serial hours across three timing models |
|---|---:|---:|
| Pilot, four scored cases and one missing-reference check | 292 | 3.8–4.3 |
| Main, one observation per SA chain | 16,624 | 122–135 |
| Main, two observations per SA chain | 30,423 | 223–246 |
| Main plus sensitivity, one observation per chain | 20,841 | 146–164 |
| Main plus sensitivity, two observations per chain | 38,240 | 266–300 |

These scenarios overlap. The estimates use the archived anonymous counts and 119 historical timings. For the full main allocation, 12,431 calls fall between 91 and 240 residues, where we lack interior timing measurements. Another 2,641 exceed the longest measured length of 271. The pilot includes a 507-residue natural control. Actual timing could fall outside the model range. See the [audit notes](audit.md) for assumptions and excluded costs.

**Run the pilot first.** If the measured times and confirmed window permit, use the two-observation allocation. Otherwise keep all 46 main families and use one observation per chain. Avoid making exact length matching a condition for entry. It would leave 23 main families with matches across all splits, including only one of the 13 longest-domain families.

No new structures were predicted. This review addresses reference coverage and cost. Experimental folding and function of complete SA outputs remain untested.

# Experimental references for the 120-family benchmark

**22 December 2026 · Internal feasibility assessment for PNASNEXUS-2026-01356**

**The [completed reference review](review/README.md) recommends 46 main and 12 sensitivity families.** The initial coverage screen below identified 77 candidates for the stochastic attention (SA) benchmark. Of those, 64 required routine checks and 13 raised specific questions. The [family inventory](families.csv) records the initial results. The [decision table](review/decisions.csv) gives the subsequent disposition of all 120 families. No new structure predictions were made.

## How many families have a suitable reference?

| What the screen found | Families |
|---|---:|
| Candidate within the working length range, routine review | 64 |
| Candidate within range, specific issue to review | 13 |
| Adequate coverage but a much shorter mapped domain | 2 |
| Too few observed positions in the mapped domain | 8 |
| Only a partial family mapping | 1 |
| Only peptide fragments in InterPro | 1 |
| No link found in the sources searched | 31 |
| **Total** | **120** |

[PDBe SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/quick.html) linked 88 families to 6,780 distinct Protein Data Bank entries. A separate search for observed positions overlapping the 6,451 eligible seed intervals found matches in 49 families, all within those 88. Of the [32 families without a SIFTS family link](unlinked.csv), only [Caprin-1](https://www.ebi.ac.uk/interpro/api/structure/pdb/entry/pfam/PF12287/?page_size=3) had an InterPro hit. Its mapped peptides cover 26 and 22 residues of a 327-residue domain. The search cannot rule out structures annotated under other identifiers.

We required at least 80% reported mapping coverage and observed alpha carbons at 80% or more of the positions in each mapped interval. The [initial screen](plan.md) found candidates for 75 families. After inspecting those results, we checked [337 chain links](sources/followup.csv) in the 12 families with insufficient coordinates and one with an unusual domain length. Four additional families passed, bringing the total to **79**. At thresholds of 90%, 95% and 100% for both measures, 73, 61 and 55 of the same candidates passed. We did not search for replacements at each cutoff.

**A family annotation can span a region missing from the coordinates.** For PF00686, [6JQB](https://www.rcsb.org/structure/6JQB) had no observed alpha carbons in its 97-position interval. The alternative [8ZRZ](https://www.rcsb.org/structure/8ZRZ) had all 96. Across 172 [chain checks](candidates.csv), the observed positions in all 178 [domain intervals](intervals.csv) agreed with the SIFTS observed segments.

## Which references need extra scrutiny?

We set aside two families whose mapped spans fell outside 80% to 125% of the median eligible seed length. This is a practical flag for possible differences in domain boundaries. For PF04086, the span was 103 residues versus a median of 278. For PF06464, it was 78 versus 113. Both passed the coverage test within the shorter interval. Verify that each interval represents the same domain as the benchmark before including it.

The other 77 include 50 X-ray, 25 electron microscopy and two solution NMR candidates. The screen raised specific questions for 13 families. Some had more than one flag.

| Question | Families |
|---|---|
| Does the reference share a UniProt accession with a seed row? | PF04119, PF05023, PF09447 |
| How should multiple mapped intervals on one chain be handled? | PF01394, PF01554, PF02026 |
| Which NMR conformer should represent the ensemble? | PF04119, PF08806 |
| How should two chains from the same experimental entry be counted? | PF01776 and PF01780 share [8A3D](https://www.rcsb.org/structure/8A3D) |
| Does the experimental evidence support the local domain at the reported resolution? | PF01442, PF03172, PF06448, PF09649 |

The last two flags were added after the screen. At this stage the resolution flag marked reported values above 3.5 angstroms for review. A different accession alone cannot establish independence.

## What would exact length matching cost?

The [coverage summary](summary.csv) uses the original sampling bands. Each row below counts families. An exact match means that a complete held-out domain has the SA output length for that same split. The last two columns count only families in the 77.

| Median seed length | Panel | Candidate in range | Exact match in at least one split | Exact match in all five |
|---|---:|---:|---:|---:|
| 25–80 | 40 | 27 | 27 | 22 |
| Above 80 through 160 | 40 | 27 | 25 | 15 |
| Above 160 through 350 | 40 | 23 | 18 | 4 |
| **All** | **120** | **77** | **70** | **41** |

Requiring exact matches in every split would leave only four of the 40 longest-domain families. Keep the [intact held-out domains](../length-check/README.md) as the main natural comparison and report exact matches separately. Reference availability also varies with seed depth. We found candidates in range for 34 of 60 families with 20–50 seed rows and 43 of 60 with 51–100.

For Reviewer 1, report sequence and structural coverage separately. The current inventory cannot support a claim of more than 100 families with experimental reference comparisons. The experimental structures describe the deposited constructs. They provide no direct measurement of folding or function for complete SA outputs. See the [audit notes](audit.md) for sources, definitions and verification.

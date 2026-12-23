# How to check the reference inventory

The [plan](plan.md) records the initial selection rule. The second search started after the first 75 candidates were known. Neither pass used prediction scores. The [family table](families.csv) retains every primary family from the [original cohort](../cohort.csv). Family identifiers link the local Pfam 36.0 release to the newer public annotations. Domain definitions can change between releases.

## Sources and boundaries

On December 22, 2026 we downloaded three files dated December 13. The [source manifest](sources/bulk.csv) records their URLs and SHA-256 digests. The [SIFTS tables](https://www.ebi.ac.uk/pdbe/docs/sifts/quick.html) identify PDB chains and observed segments. The Pfam table header gives PDB 50.26 and UniProt 2026.04. We took experimental methods and resolutions from the [wwPDB entry index](https://files.wwpdb.org/pub/pdb/derived_data/index/entries.idx). The compact archive contains the panel's [links](sources/links.csv.gz), [observed ranges](sources/segments.csv.gz) and [overlaps with complete seed intervals](sources/seed.csv.gz).

On December 22 we retrieved [PDBe domain assignments](https://www.ebi.ac.uk/training/online/courses/exploring-pdb-entry/pdb-entry-overview/domains/) and checked alpha carbons using [RCSB ModelServer](https://www.rcsb.org/docs/programmatic-access/web-apis-overview). For each candidate, we matched PDB entry, experimental method, author chain, mmCIF chain and polymer entity. We used inclusive mmCIF polymer positions within each Pfam interval and counted a position once if model 1 contained a carbon atom labeled CA at positive occupancy. Modified residues were eligible. The [reduced records](sources/observations.json.gz) retain the lookup URLs, mapping boundaries, observed positions and hashes for the chains examined. They also retain the InterPro search status and fragment spans for families without a direct SIFTS family link.

The [interval table](intervals.csv) reports the first and last **observed** author identifiers, which can fall inside the annotated interval. Internal gaps reduce the observed fraction. For repeated intervals, we used the lowest coverage across all intervals for each test. We also verified that observed positions agreed between the coordinate and segment sources. Families with multiple intervals or NMR ensembles still require a documented scoring convention.

## How the follow-up differs

For families with enough reported mapping coverage but no passing chain in the initial search, we checked all remaining eligible links. We also included PF04086 because of its unusually short mapped span. The [follow-up table](sources/followup.csv) includes the original links in these 13 families. We intersected each PDBe interval with SIFTS observed segments for the same chain and accession. Of 337 links, 62 met both coverage thresholds in this check. One was already checked, leaving 61 new coordinate checks. PF01442, PF06448, PF06464 and PF14484 gained candidates. PF06464 then raised a length flag.

The [summary](summary.csv) distinguishes the 79 coverage passes from the 77 candidates within the working length range. Columns beginning with `compatible_match` refer to the 77. The `match_any`, `match_all` and stricter coverage counts refer to the 79. The depth and length bands use the original cohort. The span check uses the median length after excluding nonstandard rows. In PF04086 that exclusion changed the median from 278.5 to 278 residues.

## Verification

From the repository root, run the following checks offline.

```sh
python -B code/analysis/sequence_benchmark/length_check.py
python -B code/analysis/sequence_benchmark/reference_inventory.py
```

The [inventory checker](../../../code/analysis/sequence_benchmark/reference_inventory.py) verifies the cohort, test ledger and control counts against pinned digests, reconstructs the comparisons from the compact sources and compares all five report tables byte for byte. The [bulk reader](../../../code/analysis/sequence_benchmark/reference_sources.py), [public lookup script](../../../code/analysis/sequence_benchmark/reference_api.py), [extended search](../../../code/analysis/sequence_benchmark/reference_followup.py) and [record extractor](../../../code/analysis/sequence_benchmark/reference_extract.py) document how the snapshot was assembled. Live databases can change, and fresh coordinate responses include request-specific metadata. Use the archived observation masks for exact replay.

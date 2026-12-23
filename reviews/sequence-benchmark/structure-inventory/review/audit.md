# Reference and cost checks

**22 December 2026 · Reproducibility notes**

The [initial screen](../README.md) checked deposited coordinates. We independently checked the selected chains against the [RCSB header files](https://www.rcsb.org/docs/programmatic-access/file-download-services) downloaded on December 22. The [header table](headers.csv) records the source URL, SHA-256 digest, chain and entity identifiers, experimental method, resolution where available, NMR ensemble information and differences annotated inside the mapped intervals. We counted a source as matching when the deposited accession covered every observed position in those intervals. Extra accessions elsewhere on a fusion chain do not invalidate that check.

The [release table](release.csv) contains accession intervals from the local [Pfam archive](archive.csv) for families with experimental links. The [overlap table](overlap.csv) compares observed UniProt positions with each accession's intervals in the original family release. We retained the largest overlap divided by the larger of the observed count and archived interval length. A value of at least 0.8 means at least 80% of each set overlaps. The comparison uses accession and coordinates. It cannot verify unchanged sequence versions or establish equivalence of the full proteins.

## How the timing estimate works

We pooled the [82 ordered comparisons](../../../evidence-audit/controls/backend_pairs.csv), [five additional jobs](../../../evidence-audit/controls/backend_prefetch.csv) and [32 local pilot measurements](../../../evidence-audit/controls/pilot_scores.csv). These 119 timings include repeats and concurrent work. Each measures an individual CPU prediction plus coordinate conversion under the [recorded settings](../../../evidence-audit/controls/reproduce.md). The projected hours are elapsed hours if calls run serially with eight threads per process. They exclude setup, input preparation, fitting, scoring, retries and AlphaFold2.

For each length in hundreds of residues, the two [fitted models](calibration.csv) add a constant, a linear term and either a quadratic or a cubic term. Least squares constrains every coefficient to be nonnegative. A third model connects the median elapsed times at successive observed lengths with straight lines, then scales quadratically outside the observed range. The range across these three calculations describes sensitivity to the timing model. It is not a confidence interval.

The [workload](workload.csv) counts identical observations once within each method and split. For anonymous outputs, we require equal length and complete agreement at all occupied positions in the archived pair counts. For complete natural domains, we use the stored sequence hash. No cross-method or cross-split saving is assumed. Actual input lengths and duplication can differ in a new run, especially where earlier training included nonstandard rows. The [budget](budget.csv) reports gross observations alongside estimated calls. Each scenario stands alone.

## Reproduce the checks

Run these commands from the repository root. They compare the stored reports with fresh calculations from the reduced data and archived pair counts. They require no downloads or structure predictions.

```sh
driver=code/analysis/sequence_benchmark
python -B "$driver/reference_inventory.py"
python -B "$driver/reference_decisions.py"
python -B "$driver/reference_budget.py"
python -B "$driver/reference_review_check.py"
```

The [release reader](../../../../code/analysis/sequence_benchmark/reference_release.py) scans the large local full-alignment archive. The [header downloader](../../../../code/analysis/sequence_benchmark/reference_headers.py) and [extractor](../../../../code/analysis/sequence_benchmark/reference_context.py) use a separate directory for public records. Future database revisions may change the headers. The stored hashes identify the records used here.

# Reference runs from 22 December 2026

This snapshot preserves the [filtered benchmark](../README.md) and the [intact refit](../intact/README.md) before the new [secondary comparisons](../followup/README.md). Each run contributed 135 anonymous input tables and seven files per split across 675 splits. All 9,720 of those files matched their separate repeat runs. The remaining 188 files preserve reports, code, natural input records and audit tables. The numerical archives contain counts and diagnostics. They contain no sampled output sequences or fitted model parameters.

The [archive index](archives.csv) gives the SHA-256 digest of each ZIP and the [member list](members.csv). The member list records individual file hashes and indicates which files were compared across repeat runs. The 18 numbered archives each hold 15 families. The [records archive](records.zip) preserves the surrounding analysis. The full source databases and archived prediction files remain in their original locations.

Run the [snapshot checker](../../../code/analysis/sequence_benchmark/benchmark_snapshot.py) from the repository root. Verification reads the contents of every ZIP. To restore the files for comparison, use a new directory. Restoration rejects a conflicting existing file.

```sh
driver=code/analysis/sequence_benchmark
python -B "$driver/benchmark_snapshot.py"
work=$(mktemp -d)
python -B "$driver/benchmark_snapshot.py" --restore "$work"
```

The three restored directories are `filtered`, `intact` and `records`. The [follow-up audit](../followup/audit.md) uses the restored intact counts. This is a local snapshot. It does not independently authenticate the original Pfam release.

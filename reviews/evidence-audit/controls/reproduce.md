# Reproducing the control audit

The [protocol](protocol.md) defines the comparisons. The [input ledger](control_inputs.csv) records the seed alignments, stored inputs and source data for the [structural audit](../structure/README.md) and [consensus replay](../consensus/README.md). All paths below start at the repository root.

## Replay without new prediction

The [local prediction archive](local_predictions.zip) contains coordinates, unrounded confidence values, atom masks, input-specific timing records and model settings. The verification script reads the compressed files directly. Use Python 3.12 with Biopython 1.85, NumPy 1.26, Matplotlib 3.9 and the bundled TM-align executable. These commands rebuild the audit summaries, sampling lists and figure using the saved prediction tables. The last command independently verifies the scores.

```sh
python -B code/analysis/structure_audit/controls.py
python -B code/analysis/structure_audit/control_bounds.py
python -B code/analysis/structure_audit/control_plot.py
python -B code/analysis/structure_audit/split_audit.py
python -B code/analysis/structure_audit/backend_check.py
python -B code/analysis/structure_audit/control_pilot.py
python -B code/analysis/structure_audit/control_summary.py
python -B code/analysis/structure_audit/control_budget.py
python -B code/analysis/structure_audit/verify_controls.py
```

The last script rereads the Stockholm files with Biopython, checks source accessions and sequence overlap, recomputes training filters, recalculates subgroup differences and checks the best possible replacement means. It also verifies the local coordinates and confidence values against the saved arrays and reruns TM-align. The direct comparison puts the local prediction first and the archived prediction second. The reference comparison puts the observed domain second. Both use five-decimal output.

## Local prediction record

The run used the [public ESMFold v1 checkpoint](https://huggingface.co/biohub/esmfold_v1/tree/75a3841ee059df2bf4d56688166c8fb459ddd97a) with [Transformers 4.57.6](https://github.com/huggingface/transformers/blob/v4.57.6/src/transformers/models/esm/modeling_esmfold.py), PyTorch 2.10.0 and Python 3.12.13 on an arm64 Mac. The model loaded only local weights, verified by SHA-256, with eight CPU threads per process, 32-bit floats, default recycling and one sequence per call. The checkpoint lacks the two regression parameters of the separate [contact prediction head](https://github.com/huggingface/transformers/blob/v4.57.6/src/transformers/models/esm/modeling_esm.py). The script disables that head so a call to it would fail. All weights used by the folding path loaded successfully.

The [fixed panel](backend_panel.csv) includes repeated inputs where bootstrap and stored rows coincide. All 185 repeated sequence hashes in the original 1,576 observations have byte-identical archived coordinates within each hash. This consistency may reflect file reuse. The separate [repeat](backend_repeat.csv) checks local repeatability on the first observation only.

Long Pkinase jobs ran concurrently with other cases. The comparison script reads completed jobs in the original panel order and applies the stopping rule to that ordered series. The timing column measures inference and coordinate conversion. Simultaneous jobs can affect elapsed time. The [cost scenarios](budget.csv) multiply the number of distinct inputs per family by that family's measured first quartile, median or third quartile. These are estimates for serial calls under the measured conditions. They exclude downloads, loading, retries, alignment, training and AlphaFold2.

To repeat inference, use a fresh copy of the project and a separate local model directory containing the pinned weights and configuration. Add `--model PATH` to the panel and pilot commands in that order. Use `--capture PATH` on the verification command in a destination without an existing prediction archive. Preserve the original run separately. The model weights are excluded from the review folder.

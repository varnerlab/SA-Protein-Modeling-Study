# How to reserve natural domains before fitting

**Design check on the eight historical families · No refitting**

The historical run used every seed row. A new split can test whether the proposed evaluation is feasible. Only a fresh fit can show how a method performs on rows it never used. The eight familiar families should remain a retrospective analysis even after refitting, since their results have informed the design.

## What the dry run checked

The [split manifest](split_dry_run.csv) assigns all 919 seed intervals from 703 UniProt accessions to five partitions within families. We reserved each partition in turn and computed gap filters on the other four. The [40 checks](split_checks.csv) found no shared accession or close match across a partition boundary under the rule below. The smallest test partition had seven rows. Source counts can be smaller than row counts. Kunitz, for example, has 99 rows from only 46 accessions.

Two outcomes affect the design.

- **Training length changes with the split.** The full PDZ alignment has 83 retained columns. Training alone retained 80 to 83 across partitions. Pkinase varied from 259 to 264. Using the original filtered columns in every fit would let the test rows influence the representation.
- **A chain start can repeat.** Two Pkinase partitions left 29 training rows for 30 chains. The [historical driver](../../../code/pfam-families/run_pfam_families.jl) samples starts with replacement in this case. Save each start and each chain identifier. Report how many distinct starting rows contributed and test sensitivity to grouping chains with the same start.

## Proposed rule for a fresh benchmark

1. Freeze the family list, alignment versions, reference availability and reasons for exclusion before measuring any method. Keep families lacking a structural reference in sequence analyses. Report coverage of naturally small families and domains longer than 80 residues separately.
2. On the raw seed alignment, connect intervals with the same source accession, identical ungapped sequences, or at least 80% sequence identity across paired standard residues that cover at least 80% of each interval. Keep whole connected groups together. The thresholds are working choices for controlling close overlap. Related proteins can still occur on both sides.
3. Assign the largest groups first to the partition with the fewest rows. Break size ties between groups by a stable hash of the family and member names, and partition ties by fewest groups then lowest partition number. The [dry-run script](../../../code/analysis/structure_audit/split_audit.py) stops if accessions or exact sequences span families. In that case assign the linked groups jointly across families before fitting.
4. Fit filters, principal components, memory, consensus, temperatures and all learned baselines on the training rows alone. Project test rows onto training columns only for aligned comparisons. Preserve each intact ungapped test interval for structural comparisons. Keep ambiguous inputs in the inventory and report any unscorable cases explicitly. The Kunitz seed includes one such ambiguous residue.
5. Evaluate all methods on the same partitions. Count each test interval once across partitions and summarize by family. Training sets overlap, so the five partitions cannot serve as five independent family replicates. Keep predictions for shortened training rows separate from intact test domains.

This procedure conditions on the deposited Pfam alignment. The original alignment may incorporate information from every seed, and the predictors may have encountered related proteins during pretraining. Describe any future result as generalization to sequences withheld from the study's fitting procedure.

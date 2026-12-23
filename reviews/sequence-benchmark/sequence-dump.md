# Recovering the generated sequences for the structural comparison

**PNASNEXUS-2026-01356 · 23 December 2026**

The structural comparison folds the same sequences the sequence comparison scored. Those
sequences were never written to disk. `evaluate.jl` stores pair counts, per-method scores and
fit metadata, so each fold's draws existed in memory and were discarded. The snapshot
archives in `reference-2026-12-22` hold the same three outputs and the comparison matrices
for the additional baselines, and no sequences either.

Generation is seeded, so the draws can be recovered by re-running rather than reconstructed
by inference. `evaluate_fold` draws from three fixed streams, `make_experiment_rng(42)` for
the chain starts, `12345` for the paired bootstrap indices and `713` for the empirical column
baseline, and it loads the published generation code out of `run_pfam_families.jl` by
SHA-256 so the sampler itself cannot drift.

## What was added

`write_sequences` in `evaluate.jl` writes one `.sequences` file per fit, holding the decoded
draw for every method: 900 rows per fold, which is 150 draws for each of the six methods. It
runs after every computation in `evaluate_fold`, consumes no random numbers, and writes only
when the `SEQUENCE_DUMP` environment variable is set, so an ordinary run produces exactly
what it always produced.

Each row records the fold, the method, the draw index, the kept alignment width and the
draw, written with a dash where the historical decoder left a position without support.

Those letters are not residues. `prepare.py` permutes the 20 letters independently within
every alignment column, using the same permutation for every row, so the statistics the
comparison reports are unaffected and it never estimates global composition. This is
deliberate and [the protocol](protocol.md) states it. The invariance is not total: where a
rule breaks a tie, the label order decides the winner. Of 826 retained pilot columns, 49
carry tied consensus counts, and 29 of those resolve to a different residue under the
original alphabet. The draws therefore carry anonymous
labels, and reading them as amino acids produces sequences that look plausible and mean
nothing. Structure prediction is not invariant to the relabeling, so they cannot be folded as
written.

## Reversing the relabeling

`derive_structural_inputs.py` rebuilds each column's permutation from the same seeded stream
`prepare.py` used, inverts it at the columns the fold retained, and writes real residues.
Inverting the permutations recovers the residue identities of the draws the benchmark
scored. That is the claim, and it is narrower than it first appears.

Stochastic attention is equivariant in distribution under a per-column permutation of the
one-hot channels. Centring is exactly equivariant and the principal component spectrum is
invariant, so the variance rule retains the same dimension, but the retained coordinates can
rotate or change sign, leaving the two memory matrices related by an orthogonal factor. The
Langevin dynamics then match only when the initial perturbation and every later Gaussian
draw are carried through that same factor, which reusing a random stream does not do. The
decoder's first-index tie rule is a second, smaller departure.

So refitting in the original alphabet under the same seeds does not reproduce these
sequences, and measurement bears that out: all 180 attention draws in the pilot differ that
way, across 28.2% of aligned positions. Carrying the states through the corresponding basis
instead reproduces every decoded draw, 34,500 of 34,500 across the main panel. The inverted
draws are therefore the sequences that were scored, which is what the structural comparison
needs, rather than a fresh sample from an equivalent procedure.

The resample control is what makes this checkable rather than merely plausible. Those draws
are training rows drawn with replacement, so reversing them has to return rows of the source
alignment exactly. The module verifies every one before it writes anything and fails the run
otherwise.

| Check | Result |
|---|---:|
| Resample draws reversed and compared against their source alignment | 101,250 |
| Exact matches | 101,250 |
| Families covered | 135 |

Composition is a second, independent check. Averaged over columns, a per-column permutation
flattens the residue frequencies, and that is the signature the unreversed draws carry: every
residue within half a point of 5%. After reversal the generated sequences track the source
alignments, with tryptophan at 1.50% against 1.50% and leucine at 12.44% against 10.64%. The
total absolute deviation from the natural rows falls from 31.69 points to 10.26.

Seven of the 135 families carry a letter outside the 20 standard residues. `prepare.py` codes
such a letter as 21 and `evaluate.jl` maps every code above the alphabet to zero, so an
unknown residue reaches the draws as a gap and cannot be told apart from one. Folding drops
those positions. The affected families are recorded rather than silently repaired, and
[the analysis plan](structure-inventory/review/comparison.md) already requires excluding
entire nonstandard seed rows in the sensitivity panel.

## Verifying the re-run

The reversal above is only worth as much as the draws it acts on, so the re-run itself was
checked against the archive rather than trusted. Every fit output was compared:

| Check | Result |
|---|---:|
| Archived fit files compared | 2,025 |
| Byte-identical | 2,025 |
| Differing | 0 |
| Missing | 0 |

That covers the `.counts`, `.scores` and `.fit` file of all 675 fits, which is 135 families
across five folds.

Reproducing the scores is necessary but not sufficient. Scores and pair counts are summaries,
and distinct sets of draws can in principle produce the same ones, so this check alone cannot
establish that the recovered draws are the scored draws. Three further checks do. Every one
of the 101,250 resample draws reverses to an exact row of its source alignment. All 69,000
main-panel attention and consensus draws match a direct replay of the sampler in the
anonymous alphabet. Each dump carries a digest `evaluate.jl` wrote beside it, which catches
a dump that was altered or swapped for another fold's after the run.

That digest is written by the same process that writes the dump, so it certifies the pair
rather than the run. Refreshing both together defeats it. What it is good for is detecting a
dump that no longer matches its own record; what establishes that the draws are the scored
draws is the resample control and the direct replay.

This check cannot detect the relabeling, which is why the resample control is needed
alongside it. Permuting labels consistently within a column leaves every pair count and every
aligned distance unchanged, so an unreversed dump reproduces the archive exactly and still
holds no residue information.

The run also confirms that the benchmark reproduces under the pinned environment recorded in
[Manifest.toml](../../code/Manifest.toml), at Julia 1.13.5.

## Reproduce

Regeneration takes about 45 seconds on twelve threads, so the dump is not committed. Storing
607,500 sequences would add bulk to the repository for something a single command recreates
byte for byte.

```sh
python3 code/analysis/sequence_benchmark/prepare.py <run>/inputs
SEQUENCE_DUMP=1 JULIA_NUM_THREADS=12 \
    julia --project=code code/analysis/sequence_benchmark/evaluate.jl <run>
cd code/analysis/sequence_benchmark && \
    python3 derive_structural_inputs.py <run> <run>/structural_inputs.csv
```

The third command reverses the relabeling and runs the resample control over every family,
which takes about three minutes.

To repeat the verification, extract `filtered/fits/*` from every archive in
`reference-2026-12-22` and compare it against `<run>/fits`.

## Which draw belongs to which chain

The [analysis plan](structure-inventory/review/comparison.md) allocates by chain, taking
observations one and four from each of the 30 chains for the full allocation and observation
one for the reduced one, so the draws have to be attributed to chains correctly. The sampler
keeps five samples per chain and pushes them in chain order, giving draw indices
`5*(c-1)+1` through `5*(c-1)+5` for chain `c`. The budget code that produced the workload
table already assumes this, at `SCENARIOS = {"one_per_chain": (0,), "two_per_chain": (0, 3)}`
in [reference_budget.py](../../code/analysis/sequence_benchmark/reference_budget.py).

An independent replay settled it rather than leaving it to a reading of the loop. Replaying
every chain from its recorded starting row under its own seed reproduced all 101,250 sampled
vectors under the chain-major ordering, against 1,350 under an interleaved ordering, those
being the draws where the two orderings coincide. The archived count matrices agree for all
675 fits under chain-major and none under interleaved.

Hamming distance does not discriminate the two orderings: within-chain and between-chain
distances agree to within half a percent either way. That similarity does not establish that
the chains mix across the whole distribution, and no claim here rests on it. The retained
observations are separated by 700 to 800 iterations, and observations one and four by 2,200.

## What this does not settle

The structural comparison folds a subset, not all 607,500 draws. The
[workload table](structure-inventory/review/workload.csv) allocates 30 draws per method per
fold under the reduced allocation, alongside the held-out natural sequences and the family's
experimental reference. Attaching the references and freezing the result with checksums is
the next step, and it is what the input manifest will record.

The plan calls for a pilot on split 1 before the allocation is chosen, and asks that the
choice between the full and reduced allocation be made on the deadline without seeing the
pilot's method rankings. The pilot covers six families and 438 observations, recorded in the
[addendum](structure-inventory/review/comparison.md) to the analysis plan.

One defect in the sensitivity panel is open. The plan requires excluding entire nonstandard
seed rows in the affected families, and those rows are still present in training in 13 of the
15 fits for PF08806, PF10182 and PF18635. Those three need refitting before that panel is
used.

Seven families in all carry a nonstandard letter, across 29 fits. The other four, PF04086,
PF05672, PF07546 and PF12317, are marked `sequence_only` in the
[decision table](structure-inventory/review/decisions.csv) and are never folded, so the main
46 families are unaffected.

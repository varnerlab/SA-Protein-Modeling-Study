# The derivation chain of the folding panel, verified 24 December 2026

Every sequence the panel folds is traced here to a committed, digest-pinned input. The chain
was re-executed end to end on 24 December 2026 and each stage reproduced its frozen digest
byte for byte. The commands are recorded so the check can be repeated rather than trusted.

## Why this document exists

The panel manifests were built during a working session and the two large intermediates lived
only in a session scratchpad, which a reboot clears. Had that happened, the frozen panel could
not have been rebuilt and the folded structures could not have been traced to the alignments
they came from. The intermediates are now archived under `artifacts/`, which `.gitignore`
excludes because this repository otherwise holds no file above four megabytes, and their
digests are committed here.

## Stage 1: the pinned fit inputs

Both files are committed, and `derive_structural_inputs.py` refuses to run unless they hash to
these values, which are the values `evaluate.jl` pinned before it fit.

    reviews/sequence-benchmark/coded_inputs.csv
      e9737bc2a1f307cdb7228601b4b6b628ab807a64b2cceb52b97842351f76ed54
    reviews/sequence-benchmark/partitions.csv
      6c834ced45a364f389c7c4b96c31086d117103f76e94b6945ca6f87d9ab7403b

## Stage 2: the fits

    artifacts/fits-run/
      3,510 files, 574 MB
      aggregate digest 3bb804d07eabb2b4ad2516b64ee60b224b265497103473b53f515fd8d055f448

The aggregate is the SHA-256 of the sorted per-file SHA-256 listing. Every file is listed
individually in `fits_manifest.csv` beside this document, whose own digest is
`9013f385ab20cc0c4b7e08cc4f40c4e96be69291749a8f943956feb854e048ca`.

This folder was one of six candidate run folders in the scratchpad. The other five are copies
that were deliberately altered for the adversarial tests of the manifest and ledger checks, and
their aggregate digests differ. This one is the unaltered run, confirmed by its reproducing
stage 3 exactly.

Generation in `evaluate.jl` is seeded, so these fits are reproducible from stage 1 in
principle. That has not been re-executed, because it would cost hours that the folding schedule
needs. The archive, not the regeneration, is what the chain currently rests on.

## Stage 3: the derived structural inputs

    artifacts/structural_inputs.csv
      188,415,563 bytes
      f9677290f9c212bce3a6c8dee4d4c685d17c57f8cf0f5a5a6b6d7b77614f4114

Rebuilt on 24 December 2026 from stages 1 and 2:

    python3 derive_structural_inputs.py artifacts/fits-run artifacts/structural_inputs.csv

The run verified 101,250 resample draws against the source alignments, covering 135 families,
5 folds, 6 methods and 150 draws each, and reproduced the digest above. Reversing the label
anonymisation is checked per draw: a reversed draw that is not a training row stops the build,
because that would mean the column permutations are not the ones the inputs were built with.

## Stage 4: the canonical panel

    reviews/sequence-benchmark/structure-inventory/review/main_reduced.csv
      3853704142f9bbf499d139a9f619dbab47b41834a2bf5d3234d4eab5f3f6a492

Rebuilt from stage 3:

    python3 build_structural_manifest.py artifacts/structural_inputs.csv main_reduced.csv \
        --allocation reduced

    16,626 observations, 16,618 distinct sequences, 46 families, splits 1 to 5
    stochastic attention 6,900, consensus 6,900, natural 2,826

The natural arm does not come from the benchmark draws. Benchmark test rows are alignment rows
already cut to the columns a fold retained, so folding them would hand the predictor a
shortened domain. The intact release stores each domain whole with its own digest, and the
builder checks every natural sequence against that digest. Both the release ledger and its
FASTA are pinned against `reviews/sequence-benchmark/intact/checksums.csv`, digest
`0ec37ded2beb172930d8a570c4e8a472b5841d5c9a9776b56834b58c814a98cc`, so a row deleted from the
ledger cannot quietly redefine the expected population.

## Stage 5: the folding order

    reviews/sequence-benchmark/structure-inventory/review/main_ordered.csv
      855a9b7b52b212df7b68bbcfff3410e0654cef215a07b9b72a9ff58e8a5784a9

Rebuilt from stage 4:

    python3 build_execution_order.py main_reduced.csv decisions.csv main_ordered.csv

    45 folding units over 46 families, seed execution-order-2026-12-24
    shared entry 8a3d folds PF01776 and PF01780 together at position 17
    first unit folds 381 observations

The ordered manifest holds exactly the record ids of stage 4, which the builder verifies. It
reorders and does not alter the canonical panel, which stays as stage 4 wrote it.

## What was verified on 24 December 2026

    stage 3 rebuilt from stages 1 and 2    digest matched
    stage 4 rebuilt from stage 3           digest matched
    stage 5 rebuilt from stage 4           digest matched

The two upstream audits were also repaired and run to completion on the same day, for the first
time on this checkout. See `reviews/sequence-benchmark/integrity/lock-refresh-2026-12-24.md`.

    integrity_check.py   7,019 seed intervals verified, 3,617 input files agree
    intact.py            918 historical, 6,451 primary, 557 supplement, 376 controls

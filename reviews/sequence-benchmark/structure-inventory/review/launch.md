# The production launch, 27 December 2026

One command, with every pin stated. Nothing here is to be improvised on the day.

## Before launching

Run the safeguard suite and require 13 of 13:

    cd code/structure-validation/esmfold-backend
    .venv/bin/python -u test_safeguards.py \
        --panel ../../../reviews/sequence-benchmark/structure-inventory/review/main_ordered.csv \
        --seed-cache predictions/pilot/cache/esmfold_v1_9533d090d45e1432 \
        --workdir /tmp/safeguards

Confirm the panel is the frozen one:

    shasum -a 256 reviews/sequence-benchmark/structure-inventory/review/main_ordered.csv
    # 855a9b7b52b212df... expected, 16,626 rows

## The command

    cd code/structure-validation/esmfold-backend
    caffeinate -i nohup .venv/bin/python -u fold.py \
        --manifest ../../../reviews/sequence-benchmark/structure-inventory/review/main_ordered.csv \
        --outdir predictions/panel \
        --expect-manifest-sha256 855a9b7b52b212df7b68bbcfff3410e0654cef215a07b9b72a9ff58e8a5784a9 \
        --expect-record-ids ../../../reviews/sequence-benchmark/structure-inventory/review/main_reduced.csv \
        --expect-config-digest 9533d090d45e1432 \
        --seed-cache predictions/pilot/cache/esmfold_v1_9533d090d45e1432 \
        --seed-cache predictions/calibration/cache/esmfold_v1_9533d090d45e1432 \
        --seed-cache predictions/cache/esmfold_v1_9533d090d45e1432 \
        --threads 8 \
        --blind \
        > predictions/panel.log 2>&1 &

Use the digest exactly as it is written in the command above. Do not recompute it from the
manifest you are about to fold and paste the result in. A pin compared against a value derived
from the same file it is meant to protect cannot detect anything: two sequences of equal length
were swapped in a private copy of the panel, the backend refused it under the frozen digest, and
passing the freshly computed digest let the altered manifest through with all 16,626 record ids
reported as verified. The `shasum` above is a check that the file still matches this document,
and the two values must agree before the run starts.

## What each part is for

`--expect-manifest-sha256` pins what is folded. `--expect-record-ids` pins the population against
the canonical panel, so a manifest that lost or gained rows cannot complete.
`--expect-config-digest` pins what does the folding: a drifted torch, tokenizer or weight file
stops the run rather than producing predictions that cannot be pooled with those already
measured. The three `--seed-cache` directories carry 606 earlier predictions into the fresh
production cache by hard link, which costs no disk and cannot alter the originals, since nothing
in the backend modifies a cache file in place. Of those, 459 are panel rows, so the run starts
with 459 of the panel's 16,618 distinct sequences already folded and 16,159 remaining. All three
directories are listed even though the top-level cache currently holds every file, so that
pruning one of them later does not silently discard completed work. `--blind` keeps confidence out of the log while the
allocation is frozen on throughput alone. `caffeinate -i` holds the machine awake; `pmset` already
reports `sleep 0`, so this is belt and braces.

`--threads 8` matches the pilot and the calibration. Changing it would not invalidate the cache,
because the thread count does not key it and folding at two and eight threads produced
byte-identical files, but it would invalidate the 119.6-hour projection, which was measured at
eight.

## Restarting after an interruption

Run the identical command again. The journal at
`predictions/panel/journal_855a9b7b52b212df.jsonl` carries the attempt history across restarts,
already folded sequences come back from the cache rather than being folded again, and a record
that has already failed twice is not attempted a third time. Do not delete the journal: it is the
only record of failures and timings from a run that did not reach its final write.

## What finishing looks like

A `COMPLETE` file appears under `predictions/panel/runs/<run id>/`. It is written only when every
one of the manifest's 16,626 record ids has a resolved observation in the journal, so its presence
means the panel is finished and not merely that one invocation ended. A run that resolves
everything it was asked for but leaves the panel short exits 0 and writes no marker, and says why.

## Deliberately not done

Running several folding processes at once would cut the wall clock by roughly the number of
workers, since the box has 32 cores and the run uses 8 threads. It is not being done. Concurrent
processes would share one cache and one journal, and the append and publish paths have not been
designed or tested for that. The schedule has about 15 days of slack, so buying time with an
untested concurrency change is the wrong trade for a run that cannot be repeated. If the schedule
slips far enough to need it, that change needs its own testing before it is used.

#!/usr/bin/env python3
"""Project the remaining panel's folding cost from everything that has been measured.

This replaces two earlier attempts of mine, both of which were wrong in the same way, and it
records the calculation rather than citing it.

The first attempt fitted seconds directly as a cubic in length. It returned a negative
intercept and predicted negative runtimes for 69 of the 438 predictions it was fitted on. The
second attempt fitted the logarithm instead but dropped the first ten predictions of each run
as a warm-up transient. That was also wrong: the pilot's first ten and second ten predictions
were all 37 residues and both averaged 3.0087 seconds, so there was no transient to remove,
and slowdowns recur well inside a run rather than clustering at its start. Dropping ten
discarded six of the eleven measurements between 161 and 250 residues, which is the interval
the calibration existed to measure.

`fit_cost.py` is kept beside this script because it documents how the budget in the structure
inventory was produced. It cannot reproduce this calculation and is not used for scheduling.

The model here is a continuous piecewise power law in length, fitted on log seconds and then
scaled so that it reproduces the measured total. Length enters as a power rather than a
polynomial because a polynomial fitted over this range turns downward at the top, and the
turn falls inside the range being projected.

Inside the five calibration bands the baseline is multiplied by that band's measured ratio,
so the twenty observations drawn to cover the gap bear directly on the hours they represent.
Outside the bands the baseline stands alone.

Usage:
    .venv/bin/python project_panel.py --panel <ordered manifest> \
        --run predictions/pilot/runs/<id> --run predictions/calibration/runs/<id> \
        --calibration <calibration manifest>
"""

import argparse
import csv
import glob
import json
import os
import sys

import numpy

BEND = 100.0
BANDS = ((156, 179), (180, 219), (220, 259), (260, 299), (300, 333))


def read_rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def measured(run_dirs):
    lengths, seconds, digests = [], [], set()
    for run in run_dirs:
        for row in read_rows(os.path.join(run, "observations.csv")):
            if row["status"] != "ok":
                continue
            lengths.append(float(row["clean_length"]))
            seconds.append(float(row["inference_seconds"]))
            digests.add(row["clean_sha256"])
    return numpy.array(lengths), numpy.array(seconds), digests


def design(lengths):
    """Continuous piecewise power law: one exponent below the bend, another above it."""
    x = numpy.log(lengths / BEND)
    below = numpy.minimum(x, 0.0)
    above = numpy.maximum(x, 0.0)
    return numpy.column_stack([numpy.ones_like(x), below, above])


def fit(lengths, seconds):
    coefficients, *_ = numpy.linalg.lstsq(design(lengths), numpy.log(seconds), rcond=None)
    baseline = numpy.exp(design(lengths) @ coefficients)
    # Scale so the baseline reproduces the measured total rather than the mean of its logs.
    scale = seconds.sum() / baseline.sum()
    return coefficients, scale


def baseline_seconds(coefficients, scale, lengths):
    return numpy.exp(design(numpy.asarray(lengths, dtype=float)) @ coefficients) * scale


def band_of(length):
    for low, high in BANDS:
        if low <= length <= high:
            return (low, high)
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--panel", required=True)
    parser.add_argument("--run", action="append", required=True)
    parser.add_argument("--calibration", required=True,
                        help="the calibration manifest, to identify its observations")
    parser.add_argument("--json", help="write the fit and projection here")
    args = parser.parse_args()

    # The baseline is fitted on the pilot alone, so that the calibration observations are not
    # used both to set the baseline and to correct it.
    pilot_runs = [r for r in args.run if "calibration" not in r]
    cal_runs = [r for r in args.run if "calibration" in r]
    Lp, tp, dp = measured(pilot_runs)
    Lc, tc, dc = measured(cal_runs)
    coefficients, scale = fit(Lp, tp)
    a, below, above = coefficients
    print(f"baseline fitted on {len(Lp)} pilot predictions "
          f"({int(Lp.min())}-{int(Lp.max())} residues)")
    print(f"  t(L) = {numpy.exp(a) * scale:.5f} * (L/{BEND:.0f})^p, "
          f"p = {below:.5f} at or below the bend, {above:.5f} above it")
    fitted = baseline_seconds(coefficients, scale, Lp)
    print(f"  median |residual| {numpy.median(numpy.abs(fitted - tp)):.1f}s, "
          f"negative predictions {(fitted < 0).sum()}, "
          f"monotone increasing {bool(numpy.all(numpy.diff(baseline_seconds(coefficients, scale, numpy.arange(30, 520))) > 0))}")

    # Band multipliers from the calibration, which the baseline has not seen.
    cal_lengths = {r["record_id"]: int(r["length"]) for r in read_rows(args.calibration)}
    multiplier = {}
    for band in BANDS:
        idx = [i for i, L in enumerate(Lc) if band_of(L) == band]
        ratios = tc[idx] / baseline_seconds(coefficients, scale, Lc[idx])
        multiplier[band] = float(numpy.mean(ratios)) if len(idx) else 1.0

    panel = read_rows(args.panel)
    folded = dp | dc
    rest = [r for r in panel if r["expected_clean_sha256"] not in folded]
    seen, distinct = set(), []
    for r in rest:
        if r["expected_clean_sha256"] not in seen:
            seen.add(r["expected_clean_sha256"])
            distinct.append(int(r["length"]))

    print(f"\nremaining {len(rest)} observations, {len(distinct)} distinct predictions")
    print(f"{'band':>12}{'calls':>8}{'multiplier':>12}{'hours':>9}")
    total = 0.0
    for band in BANDS:
        lengths = [L for L in distinct if band_of(L) == band]
        hours = baseline_seconds(coefficients, scale, lengths).sum() * multiplier[band] / 3600 \
            if lengths else 0.0
        total += hours
        print(f"{band[0]:>5}-{band[1]:<6}{len(lengths):>8}{multiplier[band]:>12.3f}{hours:>9.2f}")
    outside = [L for L in distinct if band_of(L) is None]
    hours = baseline_seconds(coefficients, scale, outside).sum() / 3600
    total += hours
    print(f"{'outside':>12}{len(outside):>8}{'-':>12}{hours:>9.2f}")
    print(f"{'TOTAL':>12}{len(distinct):>8}{'':>12}{total:>9.2f}")

    print(f"\nscenarios")
    print(f"  baseline alone, no calibration correction: "
          f"{baseline_seconds(coefficients, scale, distinct).sum()/3600:.1f} h")
    print(f"  as projected                             : {total:.1f} h")
    print(f"  with a further 30% slowdown              : {total*1.3:.1f} h")
    print(f"  with a further 50% slowdown              : {total*1.5:.1f} h")

    if args.json:
        with open(args.json, "w") as handle:
            json.dump({"coefficients": coefficients.tolist(), "scale": scale, "bend": BEND,
                       "band_multipliers": {f"{b[0]}-{b[1]}": multiplier[b] for b in BANDS},
                       "remaining_observations": len(rest),
                       "remaining_distinct": len(distinct),
                       "projected_hours": total,
                       "reserve_hours": total * 1.3}, handle, indent=2, sort_keys=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())

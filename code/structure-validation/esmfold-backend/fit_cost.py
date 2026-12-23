"""Fit folding time against input length and bracket the cost of the planned comparison.

The budget in the structure inventory was estimated before any local prediction had been
timed. This fits the measured times from a finished run and applies the fit to the per-fold
call counts and length ranges in the workload table, so the estimate can be checked against
measurement rather than carried forward.

The result is a bracket, not a point estimate. Each fold's cost is evaluated at its shortest
and at its longest input, so the true cost falls between the two columns. An earlier reading
of these timings looked faster than the budget because it was taken from the short end of the
sample before the fit was applied to the real length distribution.

Usage:
    .venv/bin/python fit_cost.py --run predictions/runs/<run_id>
"""

import argparse
import csv
import json
import os
import statistics

import numpy

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
WORKLOAD = os.path.join(
    REPO_ROOT, "reviews", "sequence-benchmark", "structure-inventory", "review", "workload.csv"
)
BUDGET = os.path.join(
    REPO_ROOT, "reviews", "sequence-benchmark", "structure-inventory", "review", "budget.csv"
)


def fit(lengths, seconds):
    """Fit seconds = a + b (L/100) + c (L/100)^3 by least squares."""
    x = numpy.asarray(lengths, dtype=float) / 100.0
    design = numpy.column_stack([numpy.ones_like(x), x, x**3])
    coefficients, *_ = numpy.linalg.lstsq(design, numpy.asarray(seconds, dtype=float), rcond=None)
    return coefficients


def predict(coefficients, length):
    """Evaluate the fit at one input length, in seconds."""
    a, b, c = coefficients
    x = length / 100.0
    return a + b * x + c * x**3


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", required=True, help="finished prediction run directory")
    args = parser.parse_args()

    with open(os.path.join(args.run, "observations.csv"), newline="") as handle:
        rows = [r for r in csv.DictReader(handle) if r["source"] == "inference"]
    lengths = [int(r["clean_length"]) for r in rows]
    seconds = [float(r["inference_seconds"]) for r in rows]
    if not rows:
        raise SystemExit(f"{args.run} holds no newly folded predictions to fit")

    coefficients = fit(lengths, seconds)
    residuals = [abs(predict(coefficients, l) - s) for l, s in zip(lengths, seconds)]
    a, b, c = coefficients
    print(
        f"fitted on {len(rows)} predictions, lengths {min(lengths)}-{max(lengths)}\n"
        f"  seconds = {a:.2f} + {b:.2f} (L/100) + {c:.2f} (L/100)^3\n"
        f"  median absolute residual {statistics.median(residuals):.2f}s, "
        f"total measured {sum(seconds):.1f}s"
    )

    with open(WORKLOAD, newline="") as handle:
        workload = list(csv.DictReader(handle))
    with open(BUDGET, newline="") as handle:
        budget = {(r["subset"], r["scenario"]): r for r in csv.DictReader(handle)}

    print(f"\n{'subset / scenario':<34} {'low (h)':>9} {'high (h)':>9} {'budget (h)':>11} {'days':>12}")
    print("-" * 80)
    groups = {}
    for row in workload:
        key = (row["group"], row["scenario"])
        low, high = groups.setdefault(key, [0.0, 0.0])
        count = int(row["distinct"])
        groups[key][0] = low + count * predict(coefficients, int(row["shortest"])) / 3600.0
        groups[key][1] = high + count * predict(coefficients, int(row["longest"])) / 3600.0

    for key in sorted(groups):
        low, high = groups[key]
        reference = budget.get(key)
        stated = f"{float(reference['power_3_hours']):.0f}" if reference else "n/a"
        print(
            f"{key[0] + ' / ' + key[1]:<34} {low:>9.0f} {high:>9.0f} {stated:>11} "
            f"{low / 24:>5.1f}-{high / 24:<6.1f}"
        )

    longest_measured = max(lengths)
    longest_planned = max(int(r["longest"]) for r in workload)
    print(
        f"\nthe longest planned input is {longest_planned} residues and the longest measured "
        f"here is {longest_measured}, so the upper bracket extrapolates"
    )

    out = os.path.join(args.run, "cost_fit.json")
    with open(out, "w") as handle:
        json.dump(
            {
                "coefficients": {"intercept": a, "linear": b, "cubic": c},
                "predictions_fitted": len(rows),
                "length_range": [min(lengths), max(lengths)],
                "median_absolute_residual_seconds": statistics.median(residuals),
                "total_measured_seconds": sum(seconds),
                "brackets_hours": {f"{k[0]}/{k[1]}": groups[k] for k in sorted(groups)},
            },
            handle,
            indent=2,
            sort_keys=True,
        )
    print(f"written to {out}")


if __name__ == "__main__":
    main()

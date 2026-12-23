"""Verify output lengths and sensitivity to the seven flagged families from archived counts."""

import argparse
import hashlib
from collections import defaultdict
from pathlib import Path
from statistics import median
from zipfile import ZipFile

import numpy as np

from census import OUT, check, read
from intact import BASE, DATA, save, table
from score import METHODS, N

REPORT = OUT / "length-check"
SNAPSHOT = OUT / "reference-2026-12-22"


def compare(family, natural, lengths):
    low, high = min(natural), max(natural)
    return dict(family=family, domains=len(natural), natural_min=low,
                natural_median=median(natural), natural_max=high, outputs=len(lengths),
                output_min=min(lengths), output_median=median(lengths), output_max=max(lengths),
                below=sum(x < low for x in lengths), above=sum(x > high for x in lengths))


def historical():
    source = OUT.parent / "evidence-audit"
    natural, predictions, outputs = defaultdict(list), defaultdict(dict), defaultdict(list)
    for row in read(source / "controls/seeds.csv"):
        if not row["ambiguity"]:
            natural[row["family"]].append(int(row["seed_length"]))
    for row in read(source / "structure/observations.csv"):
        if row["method"] == "SA generation":
            pair = predictions[row["family"], row["index"]]
            check(row["predictor"] not in pair, "duplicate prediction")
            pair[row["predictor"]] = row["sequence_sha256"], int(row["query_length"])
    for (family, index), pair in predictions.items():
        check(set(pair) == {"AF2", "ESMFold"} and pair["AF2"] == pair["ESMFold"], (family, index))
        outputs[family].append(pair["AF2"][1])
    check(natural.keys() == outputs.keys() and len(outputs) == 8 and
          all(len(values) == 50 for values in outputs.values()), "historical inputs")
    return [compare(f, values, outputs[f]) for f, values in natural.items()]


def recover(label, folder, families):
    # The first method's self-comparison follows the two natural comparison blocks.
    check(METHODS[0] == "SA", "count block order")
    fits = {(r["pfam"], r["fold"]): r for r in read(folder / "fits.csv")}
    results = defaultdict(dict)
    for archive in sorted(SNAPSHOT.glob(label + "-*.zip")):
        with ZipFile(archive) as zipped:
            for name in zipped.namelist():
                if not name.endswith(".counts"):
                    continue
                family, fold = Path(name).stem.split("-")
                if family not in families:
                    continue
                info, raw = fits[family, fold], zipped.read(name)
                check(hashlib.sha256(raw).hexdigest() == info["counts_sha256"], name)
                h, n = int(info["held"]), int(info["n"])
                start = h * (h + n)
                pairs = np.frombuffer(raw, dtype="<u2").reshape(-1, 2)
                diag = pairs[start:start + N * N:N + 1]
                check(len(diag) == N and np.all(diag[:, 0] == diag[:, 1]) and
                      np.all(diag[:, 0] > 0) and fold not in results[family], name)
                if label == "filtered":
                    check(np.all(diag[:, 0] == int(info["width"])), ("filtered width", name))
                results[family][fold] = diag[:, 0].tolist()
    check(results.keys() == families.keys(), label)
    return results


def benchmark():
    held, excluded = defaultdict(lambda: defaultdict(list)), set()
    for row in read(DATA / "ledger.csv"):
        if row["panel"] == "primary":
            if row["eligible"] == "1":
                held[row["pfam"]][row["fold"]].append(int(row["length"]))
            else:
                excluded.add((row["pfam"], row["index"]))
    flagged = {family for family, _ in excluded}
    check(len(held) == 120 and len(flagged) == 7 and flagged <= held.keys(), "primary roster")
    training = defaultdict(set)
    for row in read(OUT / "integrity/training_rows.csv"):
        key = row["pfam"], row["index"]
        if key in excluded and row["kept"] == "1":
            training[key].add(row["fold"])
    check(len(excluded) == 11 and all(len(training[key]) == 4 for key in excluded), "flagged training rows")
    scores = {(r["pfam"], r["view"]): r for r in read(BASE / "family.csv") if r["method"] == "SA"}
    paired = read(BASE / "paired.csv")
    lengths, differences, coverage = [], [], []
    for label, folder, view in [("filtered", OUT, "previous_union"), ("intact", BASE, "intact_union")]:
        generated = recover(label, folder, held)
        for family, tests in sorted(held.items()):
            outputs = generated[family]
            check(tests.keys() == outputs.keys() == set("12345"), family)
            # Compare each intact test domain only with its own split's filtered width.
            if label == "filtered":
                for fold, domains in sorted(tests.items()):
                    width = outputs[fold][0]
                    coverage.append(dict(family=family, fold=fold, sa_length=width, held=len(domains),
                                         same_length=domains.count(width)))
            stats = compare(family, [x for group in tests.values() for x in group],
                            [x for group in outputs.values() for x in group])
            score = scores[family, view]
            for key, field in [("domains", "held"), ("outputs", "outputs"), ("above", "longer_than_max"),
                               ("natural_median", "median_test"), ("output_median", "median_output")]:
                check(stats[key] == float(score[field]), (view, family, key))
            lengths.append(dict(view=view, flagged=int(family in flagged), **stats,
                                constant_length_folds=sum(len(set(group)) == 1 for group in outputs.values()),
                                variable_test_folds=sum(len(set(group)) > 1 for group in tests.values())))
        for group, families in [("primary", set(held)), ("unflagged", set(held) - flagged)]:
            for method in ("consensus_noise", "tree", "potts"):
                rows = [r for r in paired if r["pfam"] in families and r["view"] == view and r["method"] == method]
                check(len(rows) == len(families) and {r["pfam"] for r in rows} == families, (view, method))
                for metric in ("forward", "reverse", "error"):
                    delta = [float(r[metric]) for r in rows]
                    differences.append(dict(group=group, view=view, control=method, metric=metric,
                                            families=len(rows), median_sa_minus_control=median(delta),
                                            positive=sum(x > 0 for x in delta), negative=sum(x < 0 for x in delta),
                                            ties=delta.count(0)))
    return lengths, differences, coverage


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true", help="write missing tables before checking")
    args = parser.parse_args()
    lengths, differences, coverage = benchmark()
    for name, rows in [("historical", historical()), ("families", lengths),
                       ("differences", differences), ("coverage", coverage)]:
        save(REPORT / (name + ".csv"), table(rows), args.create)
        print(name, len(rows), "rows verified")

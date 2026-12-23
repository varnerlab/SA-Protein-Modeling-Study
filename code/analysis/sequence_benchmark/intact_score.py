"""Score the original and refitted count tables against the same intact reference domains."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np

from additional import MODELS, fixed, pair_counts
from census import OUT, check, digest, read
from intact import BASE, DATA, save, table, verify
from intact_run import arrays, locked
from score import METHODS, N, nearest, pair_values, pct, valid
from summarize import resamples

OTHERS = (*MODELS, "potts")
ALL = (*METHODS, *OTHERS)
VIEWS = ("previous_union", "intact_union", "intact_shared")


@lru_cache(None)
def prior():
    return {(r["pfam"], int(r["fold"]), r["control"]): r["sha256"]
            for p in ("comparators", "potts") for r in read(OUT/p/"fits.csv")}


def counts(folder, pf, j, old):
    stem = folder/"fits"/f"{pf}-{j}"
    info, = read(stem.with_suffix(".fit"))
    n, h = int(info["n"]), int(info["held"])
    for ext in ("counts", "scores"):
        info[ext+"_sha256"] = digest(stem.with_suffix("."+ext))
    if old:
        prior_info = fixed()[2][pf, j]
        check(all(prior_info[k] == v for k, v in info.items()), ("earlier fit", stem))
    buf = np.fromfile(stem.with_suffix(".counts"), "<u2")
    pos = 0

    def take(a, b):
        nonlocal pos
        stop = pos+2*a*b
        result = buf[pos:stop].reshape((2, a, b), order="F")
        pos = stop
        return result
    natural = take(h, h), take(h, n)
    models = {}
    for r in read(stem.with_suffix(".scores")):
        models[r["method"]] = (take(N, N), take(N, n), take(N, h), 0)
    check(pos == len(buf) and tuple(models) == METHODS, stem)
    for m in OTHERS:
        path = folder/("potts" if m == "potts" else "additional")/f"{pf}-{j}-{m}.npz"
        info[m+"_sha256"] = digest(path)
        if old:
            check(info[m+"_sha256"] == prior()[pf, j, m], path)
        with np.load(path) as data:
            models[m] = data["within"], data["training"], data["testing"], int(data["inserted"])
            if m == "potts":
                check(int(data["positions"]) == int(info["width"]), path)
    return info, natural, models


def identity(count, left, right, shared):
    equal, overlap = count
    a, b = left[:, None], right[None, :]
    check(np.all(equal <= overlap) and np.all(overlap <= np.minimum(a, b)), "bad denominator")
    if shared:
        ok = (overlap > 0) & (5*overlap >= 4*np.maximum(a, b))
        return np.divide(100.*equal, overlap, where=ok, out=np.full(equal.shape, np.nan))
    union = a+b-overlap
    check(np.all(union > 0), "empty union")
    return 100.*equal/union


def vector(x):
    return np.array(x.split(), int)


def one_fold(folder, previous, pf, j):
    train, test, cols = arrays(folder, pf, j)
    size, tsize = np.count_nonzero(test, 1), np.count_nonzero(train, 1)
    a, b = pair_counts(test, test), pair_counts(test, train)
    missing = size-np.count_nonzero(test[:, cols], 1)
    row = locked()[pf]
    where = vector(row["folds"]) == j
    check(np.count_nonzero(train) == np.count_nonzero(train[:, cols]), "lost training labels")
    fit, natural, clean = counts(folder, pf, j, False)
    check(np.array_equal(natural[0], pair_counts(test[:, cols], test[:, cols])) and
          np.array_equal(natural[1], b), (pf, j, "independent count check"))
    check(np.array_equal(vector(fit["columns"]), cols+1) and int(fit["fold"]) == j
          and int(fit["width"]) == len(cols) and int(fit["held"]) == len(size)
          and int(fit["n"]) == len(train) and np.array_equal(vector(fit["kept"]), np.flatnonzero(~where)+1),
          ("masks", pf, j))
    old, _, before = counts(previous, pf, j, True)
    original_test = np.flatnonzero(np.array(fixed()[1][pf]) == j)+1
    ix = np.flatnonzero(np.isin(original_test, vector(row["indices"])[where]))
    check(np.array_equal(original_test[ix], vector(row["indices"])[where]), pf)
    same = (len(original_test) == len(ix) and np.array_equal(vector(old["columns"]), cols+1)
            and np.array_equal(vector(old["kept"]), vector(row["indices"])[~where]))
    if same:
        for method in ALL:
            check(all(np.array_equal(x, y) for x, y in zip(before[method], clean[method], strict=True)),
                  ("unchanged inputs gave different counts", pf, j, method))
    info = dict(pfam=pf, panel=row["panel"], **fit, original_width=test.shape[1], old_width=old["width"],
                test_labels=size.sum(), training_labels=tsize.sum(), unsupported_labels=missing.sum(),
                unsupported_rows=int((missing > 0).sum()), identical_inputs=int(same))
    by_view = {}
    for view in VIEWS:
        shared = view == "intact_shared"
        ref = pair_values(identity(a, size, size, shared))
        tr_ref = nearest(identity(b, size, tsize, shared))
        models = {}
        first = view == "previous_union"
        for method, (within, tr, te, inserted) in (before if first else clean).items():
            length = np.diag(within[1]).astype(int)
            check(np.array_equal(within, within.transpose(0, 2, 1)) and np.array_equal(np.diag(within[0]), length)
                  and len(length) == N and np.all(length > 0), (pf, j, method, "empty or inconsistent output"))
            own = pair_values(identity(within, length, length, shared))
            cross = identity(te[:, :, ix] if first else te, length, size, shared)
            training = np.array([]) if first else nearest(identity(tr, length, tsize, shared))
            models[method] = dict(own=own, length=length, forward=nearest(cross), reverse=nearest(cross.T),
                                  training=training, inserted=inserted)
        by_view[view] = dict(ref=ref, training=tr_ref, size=size, models=models)
    return info, by_view


def mean(x):
    return float(np.mean(x)) if len(x) else ""


def family(args):
    folder, previous, pf = args
    fits, records = zip(*(one_fold(folder, previous, pf, j) for j in range(1, 6)))
    scores, contrasts = [], []
    for view in VIEWS:
        group = [r[view] for r in records]
        sizes = np.concatenate([r["size"] for r in group])
        tr_ref = valid(np.concatenate([r["training"] for r in group]))
        for method in ALL:
            def pool(key, m=method):
                return np.concatenate([r["models"][m][key] for r in group])
            usable = [r for r in group if len(r["ref"]) and len(r["models"][method]["own"])
                      and len(r["models"]["SA"]["own"])]
            npairs = sum(len(r["ref"]) for r in usable)
            eligible = len(usable) >= 3 and npairs >= 10
            row = dict(pfam=pf, panel=locked()[pf]["panel"], view=view, method=method, eligible=int(eligible),
                       folds=len(usable), test_pairs=npairs,
                       output_pairs=sum(len(r["models"][method]["own"]) for r in usable),
                       held=len(sizes), outputs=N*5, median_test=float(np.median(sizes)),
                       median_output=float(np.median(pool("length"))), inserted=sum(r["models"][method]["inserted"] for r in group),
                       longer_than_max=int((pool("length") > sizes.max()).sum()),
                       natural_training=mean(tr_ref), natural_training_n=len(tr_ref))
            for key in ("training", "forward", "reverse"):
                values = valid(pool(key))
                row[key] = mean(values)
                row[key+"_n"] = len(values)
            row["above90"] = int((pool("training") > 90).sum()) if row["training_n"] else ""
            row["error"] = row["sa_error"] = ""
            if eligible:
                target = pct(np.concatenate([r["ref"] for r in usable]))
                for m, field in [(method, "error"), ("SA", "sa_error")]:
                    own = np.concatenate([r["models"][m]["own"] for r in usable])
                    row[field] = float(abs(pct(own)-target).mean())
            scores.append(row)
            if method == "SA" or not eligible:
                continue
            sa, other = pool("reverse", "SA"), pool("reverse")
            common = np.isfinite(sa) & np.isfinite(other)
            diff = dict(pfam=pf, panel=row["panel"], view=view, method=method, error=row["sa_error"]-row["error"],
                        forward="", reverse=mean(sa[common]-other[common]), reverse_n=int(common.sum()),
                        training="", length_ratio=row["median_output"]/row["median_test"])
            for key in ("training", "forward"):
                sa_values, values = valid(pool(key, "SA")), valid(pool(key))
                if len(sa_values) and len(values):
                    diff[key] = mean(sa_values)-mean(values)
            contrasts.append(diff)
    return fits, scores, contrasts


def summary(contrasts):
    cohort = {r["pfam"]: r for r in read(OUT/"cohort.csv")}
    incomplete = {r["pfam"] for r in read(DATA/"ledger.csv") if r["nonstandard"] or r["confirmed"] != r["length"]}
    groups = defaultdict(list)
    for r in contrasts:
        for group in (r["panel"], "corroborated" if r["panel"] == "primary" and r["pfam"] not in incomplete else ""):
            if group:
                groups[group, r["view"], r["method"]].append(r)
    results = []
    for (panel, view, method), rows in groups.items():
        for key in ("error", "forward", "reverse", "training"):
            part = [r for r in rows if r[key] != ""]
            if not part:
                continue
            values = np.array([r[key] for r in part])
            low = high = ""
            if panel == "primary":
                indices = resamples([cohort[r["pfam"]] for r in part])
                low, high = np.percentile(np.median(values[indices], 1), [2.5, 97.5])
            results.append(dict(group=panel, view=view, control=method, endpoint=key, families=len(values),
                                median=np.median(values), low=low, high=high, positive=int((values > 0).sum()),
                                negative=int((values < 0).sum()), ties=int((values == 0).sum())))
    return results


def run(folder, previous, workers, create):
    verify(scratch=folder)
    check(folder.resolve() != previous.resolve(), "separate run directories required")
    fits, scores, paired = [], [], []
    with ProcessPoolExecutor(workers) as pool:
        for f, s, p in pool.map(family, [(folder, previous, pf) for pf in locked()]):
            fits.extend(f)
            scores.extend(s)
            paired.extend(p)
    check(len(fits) == 675 and len(scores) == 4050 and sum(int(r["held"]) for r in fits) == 7008, "coverage")
    for name, records in [("fits", fits), ("family", scores), ("paired", paired), ("summary", summary(paired))]:
        save(BASE/(name+".csv"), table(records), create)
    print(len(fits), "splits checked.", sum(r["identical_inputs"] for r in fits), "unchanged splits reproduced.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", type=Path)
    cli.add_argument("previous", type=Path)
    cli.add_argument("--workers", type=int, default=6)
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    run(args.folder, args.previous, args.workers, args.create)

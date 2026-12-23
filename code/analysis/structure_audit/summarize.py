"""Estimate conditional chain contrasts, sampling sensitivity and within-family predictor agreement."""

from collections import defaultdict
from itertools import product

import numpy as np
from scipy.stats import false_discovery_control, spearmanr

from references import OUT, check, read, save
from score import GEN, METRICS

SIGNS = np.array(list(product((-1, 1), repeat=10)))
KEYS = ("tm_ref", "plddt_ca")
ALL = (*METRICS, "tm_whole_chain", "plddt_ca", "plddt_all_atoms", "query_length")


def arr(rows, field):
    return np.array([float(r[field]) for r in rows])


def group_by(rows, *keys):
    groups = defaultdict(list)
    for r in rows:
        groups[tuple(r[k] for k in keys)].append(r)
    return groups


def contrast(g, stored, field, seed):
    chains = group_by(g, "sa_chain")
    check(len(chains) == 10 and all(len(x) == 5 for x in chains.values()), "Chain size")
    means = np.array([arr(group, field).mean() for group in chains.values()])
    s = arr(stored, field)
    deviations = means - s.mean()
    effect = deviations.mean()
    p = np.mean(abs(SIGNS @ deviations/len(means)) >= abs(effect)-1e-12)
    rng = np.random.default_rng(seed)
    boot = rng.choice(means, (10000, 10)).mean(axis=1) - rng.choice(s, (10000, len(s))).mean(axis=1)
    lo, hi = np.percentile(boot, [2.5, 97.5])
    return dict(sa_chains=len(means), n_sa=len(g), n_stored=len(s), sa=means.mean(), stored=s.mean(),
                difference=effect, conditional_p=p, sensitivity_lo=lo, sensitivity_hi=hi)


def summaries(rows, families):
    stats, comparisons = [], []
    groups = group_by(rows, "family", "predictor", "method")
    for (f, predictor, method), sample in groups.items():
        for field in ALL:
            v = arr(sample, field)
            q1, med, q3 = np.percentile(v, [25, 50, 75])
            cutoff = {"tm_ref": .5, "plddt_ca": 70}.get(field)
            stats.append(dict(family=f, predictor=predictor, method=method, metric=field, n=len(v),
                              mean=v.mean(), minimum=v.min(), q1=q1, median=med, q3=q3, maximum=v.max(),
                              threshold=cutoff, count_above=sum(v > cutoff) if cutoff else "",
                              fraction_above=np.mean(v > cutoff) if cutoff else ""))
    for predictor, field in product(("ESMFold", "AF2"), KEYS):
        batch = []
        for i, f in enumerate(families):
            g, stored = [groups[f, predictor, m] for m in (GEN, "Stored")]
            result = contrast(g, stored, field, [20261222, i])
            batch.append(dict(family=f, predictor=predictor, metric=field, **result))
        adjusted = false_discovery_control(arr(batch, "conditional_p"), method="bh")
        comparisons.extend(dict(r, conditional_q=q) for r, q in zip(batch, adjusted, strict=True))
    save("distributions", stats)
    save("contrasts", comparisons)


def paired(rows):
    pairs, stats, gallery = [], [], []
    for (f, method, index), sample in group_by(rows, "family", "method", "index").items():
        if method not in (GEN, "Stored"):
            continue
        by = {r["predictor"]:r for r in sample}
        e, a = by["ESMFold"], by["AF2"]
        check(e["sequence_sha256"] == a["sequence_sha256"] and len(sample) == 2, f)
        rec = dict(family=f, method=method, index=index, sequence_sha256=e["sequence_sha256"],
                   esm_observation=e["observation"], af_observation=a["observation"], gallery=a["gallery"])
        for key in ALL:
            rec.update({f"esm_{key}": e[key], f"af_{key}": a[key], f"delta_{key}": float(a[key])-float(e[key])})
        pairs.append(rec)
        if int(a["gallery"]):
            gallery.append(rec)
    check(len(pairs) == 776 and len(gallery) == 8, "AF2 pairing")
    for (family, method), group in group_by(pairs, "family", "method").items():
        for key in (*KEYS, "rmsd"):
            x, y = arr(group, "esm_"+key), arr(group, "af_"+key)
            stats.append(dict(family=family, method=method, metric=key, n=len(group),
                              mean_af_minus_esm=(y-x).mean(), mean_abs_gap=abs(y-x).mean(),
                              spearman=spearmanr(x,y).statistic))
    save("predictor_pairs", pairs)
    save("agreement", stats)
    save("gallery", gallery)


def sensitivities(rows):
    by_id = {r["observation"]: r for r in rows}
    individual = read(OUT/"domain_scores.csv")
    results = []
    for (family, domain), batch in group_by(individual, "family", "domain").items():
        for pred in ("ESMFold", "AF2"):
            groups = defaultdict(list)
            for r in batch:
                observation = by_id[r["observation"]]
                if observation["predictor"] == pred:
                    groups[observation["method"]].append(r)
            a, s = [arr(groups[m], "tm_ref") for m in (GEN, "Stored")]
            results.append(dict(family=family, predictor=pred, domain=domain, analysis=batch[0]["analysis"],
                                sa=a.mean(), stored=s.mean(), difference=a.mean()-s.mean()))
    save("reference_sensitivity", results)

    # Post hoc check of normalization and the availability of equal-length controls.
    length_rows = []
    for (f, pred), batch in group_by(rows, "family", "predictor").items():
        g = [r for r in batch if r["method"] == GEN]
        s = [r for r in batch if r["method"] == "Stored"]
        lengths = set(r["query_length"] for r in g)
        check(len(lengths) == 1, f)
        equal = [r for r in s if r["query_length"] in lengths]
        total = dict(family=f, predictor=pred, sa_length=g[0]["query_length"],
                     stored_mean_length=arr(s, "query_length").mean(), n_stored=len(s), n_same=len(equal))
        for name in ("tm_ref", "tm_query", "tm_whole_chain", "ref_coverage", "query_coverage"):
            total["delta_"+name] = arr(g, name).mean() - arr(s, name).mean()
        total["delta_tm_ref_same_length"] = arr(g, "tm_ref").mean()-arr(equal, "tm_ref").mean() if equal else ""
        length_rows.append(total)
    save("length_sensitivity", length_rows)


def run():
    observations = read(OUT/"observations.csv")
    families = list(dict.fromkeys(r["family"] for r in observations))
    check(len(observations) == 2352 and len(families) == 8, "Inventory")
    summaries(observations, families)
    paired(observations)
    sensitivities(observations)


if __name__ == "__main__":
    run()

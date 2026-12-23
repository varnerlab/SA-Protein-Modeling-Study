"""Independent family-level cross-validation and aggregate checks of published assay summaries."""

from collections import Counter, defaultdict

import numpy as np

from records import CODE, SEEDS, fasta, provenance, require, save, table


def check_scaling():
    folder = CODE / "beta-prediction/data"
    cases = [r for r in table(folder / "beta_prediction_data.csv") if r["Source"] == "Pfam"]
    require(len(cases) == len({r["Family"] for r in cases}) == 8, "Expected eight family rows")
    historical = {r["Family"]: float(r["predicted"]) for r in table(folder / "beta_loocv_8family.csv")}
    y = np.array([float(r["β_star"]) for r in cases])
    depth = np.array([float(r["K"]) for r in cases])
    d = np.array([float(r["d"]) for r in cases])
    rows = []
    for name, predictor in [("mean", np.zeros_like(y)), ("K", depth), ("log K", np.log(depth)),
                            ("d", d), ("sqrt d", np.sqrt(d))]:
        x = np.column_stack([np.ones(len(y)), predictor])
        pred = np.empty_like(y)

        # Leave each whole family out. The 25 WW subsamples never enter these fits.
        for i in range(len(y)):
            keep = np.arange(len(y)) != i
            coef = np.linalg.lstsq(x[keep], y[keep], rcond=None)[0]
            pred[i] = x[i] @ coef
            if name == "sqrt d":
                require(abs(pred[i] - historical[cases[i]["Family"]]) < 1e-10, "LOO mismatch")
        rows.append(dict(predictor=name, families=len(y), unique_outcomes=len(set(y)),
                         rmse=np.sqrt(np.mean((y-pred)**2)), mae=np.mean(abs(y-pred)),
                         predictive_r2=1 - np.sum((y-pred)**2)/np.sum((y-y.mean())**2)))
    return rows


def observations(k, file, prefix):
    # Reproduce the archive's reference mapping. Report conflicts rather than assuming a repair.
    assays = defaultdict(dict)
    wild = {}
    for r in table(CODE / "dms-validation/data" / file):
        label = r["mutant"]
        if ":" in label:
            continue
        pos = int(label[1:-1])
        require(wild.setdefault(pos, label[0]) == label[0], "Conflicting reference residues")
        require(label[-1] not in assays[pos], "Duplicate experimental entry")
        assays[pos][label[-1]] = int(r["DMS_score_bin"])

    stored = fasta(SEEDS / k / "stored_sequences.fasta")
    [(name, reference)] = [(name, s) for name, s in stored if prefix in name]
    start, end = map(int, name.split("/")[1].split("-"))
    columns = list(zip(*(s for _, s in stored), strict=True))
    counts = [Counter(c for c in col if c not in ".-") for col in columns]
    consensus = [c.most_common(1)[0][0] for c in counts]
    mapping = {}
    pos = start
    for j, letter in enumerate(reference):
        if letter not in ".-":
            if pos in assays:
                mapping[j] = (pos, wild[pos] == letter)
            pos += 1
    require(pos == end+1, "Check filtered reference length")
    generated = fasta(SEEDS / k / "sa_generation_sequences.fasta")
    require(len(generated) == 150, "Unexpected archived sample count")
    matched = []
    for i, (_, seq) in enumerate(generated):
        require(len(seq) == len(columns) and not set(seq).intersection(".-"), k)
        for j, (pos, agrees) in mapping.items():
            if seq[j] == consensus[j] or seq[j] not in assays[pos]:
                continue
            measured = assays[pos]
            # The historical null gives equal weight to every assayed alternative at this site.
            uniform = np.mean(list(measured.values()))
            # Sensitivity to the stored frequencies among tested non-consensus residues.
            weights = {a: counts[j][a] for a in measured if a != consensus[j]}
            total = sum(weights.values())
            weighted = sum(measured[a]*w for a, w in weights.items()) / total if total else None
            matched.append((i//5, (pos, seq[j]), agrees, measured[seq[j]], uniform, weighted))
    return matched, len(mapping), sum(not same for _, same in mapping.values())


def summarize(family, events, sites, conflicts, historical):
    rows = []
    exact = [e for e in events if e[2]]
    saved = historical[family]
    require(len(events) == int(saved["n_matched"]), "Matched count changed")
    for label, sample, column in [
        ("historical", events, 4),
        ("reference agrees", exact, 4),
        ("stored frequency", [e for e in exact if e[5] is not None], 5),
    ]:
        # Keep the assay and alignment fixed. Resample entire SA chains, retaining event weights.
        values = np.zeros((30, 3))
        distinct = {}
        for event in sample:
            chain, key, _, observed = event[:4]
            values[chain] += (1, observed, event[column])
            distinct[key] = observed - event[column]
        n, obs, base = values.sum(axis=0)
        require(np.all(values[:, 0] > 0), "Missing chains")
        if label == "historical":
            require(abs(obs/n - float(saved["obs_tol_rate"])) <= .000051, "Observed mismatch")
            require(abs(base/n - float(saved["posmatched_null_rate"])) <= .000051, "Null mismatch")
        rng = np.random.default_rng(20261222)
        draws = rng.integers(30, size=(10000, 30))
        size, successes, expected = values[draws].sum(axis=1).T
        lo, hi = np.quantile(100*(successes-expected)/size, [.025, .975])
        rows.append(dict(family=family, comparison=label, original_sites=sites, conflicts=conflicts,
                         events=len(sample), unique_entries=len(distinct), observed_rate=obs/n,
                         reference_rate=base/n, difference_pp=100*(obs-base)/n,
                         chain_lo_pp=lo, chain_hi_pp=hi, unique_difference_pp=100*np.mean(list(distinct.values()))))
    return rows


def run():
    historical = {r["family"]: r for r in table(CODE / "dms-validation/results/dms_position_matched_null.csv")}
    results = []
    for family, k, file, prefix in [
        ("PDZ", "PF00595", "DLG4_RAT_McLaughlin_2012.csv", "DLG4_RAT/313"),
        ("SH3", "PF00018", "GRB2_HUMAN_Faure_2021.csv", "GRB2_CHICK"),
    ]:
        results.extend(summarize(family, *observations(k, file, prefix), historical))
    save("assays", results)
    save("scaling", check_scaling())
    provenance("evidence")


if __name__ == "__main__":
    run()

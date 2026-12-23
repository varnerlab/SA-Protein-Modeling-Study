"""Rescore only the archived, sequence-verified prediction inventory."""

import json
import re
import statistics as st
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache

from references import DOM, HISTORY, OUT, ROOT, SRC, SV, TM, check, digest, read, save

METRICS = ("tm_ref", "tm_query", "rmsd", "aligned", "ref_coverage", "query_coverage")
GEN = "SA generation"


def align(prediction, domain, rotation=None):
    # A new alignment to a cropped reference changes both the fit and the distance scale.
    args = [TM.relative_to(ROOT), prediction, (DOM/domain).relative_to(ROOT)]
    if rotation is not None:
        args.extend(["-m", rotation])
    text = subprocess.check_output(args, cwd=ROOT, text=True)
    nq, nr = map(int, re.findall(r"Length of Chain_[12]:\s*(\d+)", text))
    a, b = re.search(r"Aligned length=\s*(\d+), RMSD=\s*([\d.]+)", text).groups()
    aligned = int(a)
    query, ref = [float(re.search(r"TM-score=\s*([\d.]+).*?Chain_"+i, text).group(1))
                  for i in ("1", "2")]
    check(0 < aligned <= min(nq, nr) and 0 <= min(query, ref) <= max(query, ref) <= 1, prediction)
    return dict(ref_length=nr, query_length=nq, tm_ref=ref, tm_query=query,
                rmsd=float(b), aligned=aligned, ref_coverage=aligned/nr, query_coverage=aligned/nq)


def verify():
    for src in read(OUT/"sources_v1.csv"):
        check(digest(SRC/src["file"]) == src["sha256"], src["file"])
    for inventory in [OUT/"scoring_inputs.csv", HISTORY.parent/"structure_inputs.csv"]:
        for src in read(inventory):
            check(digest(ROOT/src["file"]) == src["sha256"], src["file"])
    domains = defaultdict(list)
    for r in read(OUT/"manifest_v1.csv"):
        check(digest(DOM/r["domain"]) == r["domain_sha256"], r["domain"])
        domains[r["family"]].append(r)
    observations = read(HISTORY)
    paired = {(r["family"], r["method"], r["index"]): r["sequence_sha256"]
              for r in observations if r["predictor"] == "ESMFold"}
    af = [r for r in observations if r["predictor"] == "AF2"]
    check(len(paired) == 1576 and len(af) == 776 and len(domains) == 8, "observations")
    for r in af:
        check(paired[r["family"], r["method"], r["index"]] == r["sequence_sha256"], r["file"])
    return observations, domains


def prepare(rows):
    # Only complete filename matches are permitted when joining confidence reports.
    selections = defaultdict(list)
    hashes = []
    for r in rows:
        path = ROOT/r["file"]
        ca = [float(s[60:66]) for s in path.read_text().splitlines()
              if s.startswith("ATOM ") and s[12:16].strip() == "CA"]
        scale = 100 if r["predictor"] == "ESMFold" else 1
        r.update(query_length=len(ca), plddt_ca=scale*st.mean(ca), json_mean="", gallery=0, legacy=0)
        check(0 <= r["plddt_ca"] <= 100, path)
        if r["predictor"] == "AF2" and r["method"] == GEN:
            name = path.stem.replace("_unrelaxed_", "_scores_") + ".json"
            js = SV/"colabfold_output"/path.parts[-3]/"sa_generation"/name
            if js.exists():
                values = json.loads(js.read_text())["plddt"]
                check(len(ca) == len(values), js)
                diff = max(abs(a-b) for a,b in zip(ca, values))
                check(diff <= .011, (js, diff))
                r["json_mean"] = st.mean(values)
                hashes.append(dict(file=str(js.relative_to(ROOT)), sha256=digest(js)))
            selections[r["family"]].append(r)
    results = []
    for f, group in selections.items():
        reports = [r for r in group if r["json_mean"] != ""]
        check(len(group) == 50 and len(reports) == (1 if f == "PDZ" else 50), f)
        old = max(reports, key=lambda r: (r["json_mean"], -int(r["index"])))
        new = max(group, key=lambda r: (r["plddt_ca"], -int(r["index"])))
        old["legacy"] = new["gallery"] = 1
        results.append(dict(family=f, json_count=len(reports), coordinates=len(group),
                            legacy_index=old["index"], legacy_json=old["json_mean"],
                            legacy_ca=old["plddt_ca"], selected_index=new["index"], selected_ca=new["plddt_ca"]))
    save("confidence_inputs", hashes)
    save("selection", results)


def main():
    rows, domains = verify()
    prepare(rows)
    # Score repeated archived coordinates once per domain, retaining all sampling multiplicities.
    keys = {}
    for r in rows:
        for d in domains[r["family"]]:
            keys.setdefault((digest_cache(r["file"]), d["domain"]), (r["file"], d["domain"]))
    with ThreadPoolExecutor(max_workers=5) as pool:
        scores = dict(zip(keys, pool.map(lambda args: align(*args), keys.values()), strict=True))
    detailed, summary = [], []
    for i, r in enumerate(rows, start=1):
        primary = []
        for d in domains[r["family"]]:
            s = scores[digest_cache(r["file"]), d["domain"]]
            check(s["query_length"] == r["query_length"] and int(d["observed"]) == s["ref_length"], d)
            detailed.append(dict(observation=i, family=r["family"], analysis=d["analysis"], repeat=d["repeat"],
                                 model=d["model"], domain=d["domain"], **s))
            if d["analysis"] == "primary":
                primary.append(s)
        metrics = {field: st.mean(s[field] for s in primary) for field in METRICS}
        summary.append(dict(observation=i, **r, n_domains=len(primary), **metrics))
    save("domain_scores", detailed)
    save("observations", summary)
    print(len(summary), "observations,", len(detailed), "domain comparisons,", len(scores), "distinct fits.")


@lru_cache(None)
def digest_cache(file):
    return digest(ROOT/file)


if __name__ == "__main__":
    main()

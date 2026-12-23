"""Adjudicate experimental reference provenance without reading any prediction scores."""

import argparse
from collections import Counter, defaultdict

from reference_release import DECISION
from reference_sources import REPORT, check, digest, panel, read, save, table, unpack

# The pilot checks a repeat, a medium-length case, a large complex, a long input and missing evidence.
PILOT = {"PF01394", "PF04280", "PF01776", "PF07814", "PF03474"}


def source_audit():
    for path, expected in [
        (REPORT / "families.csv", "9f2a9ff4450f91527ff88fe364765de060333c6c0a90ec587eab2632500ca541"),
        (REPORT / "intervals.csv", "b76fccfb8b88caa1e5b1e502bd1c6ff0a4a42307420373e37c340ab5334a4c87"),
        (DECISION / "headers.csv", "b66be5ee4a8ace24e2d70a28eb058c20c063a17ce48670ff0f62ad9dea574e07"),
        (DECISION / "release.csv", "c695ba59d18043d921bd62224f0a9ac9ac25cfe12da60ab124e4701264d30747"),
    ]:
        check(digest(path) == expected, path)
    families = read(REPORT / "families.csv")
    headers = {r["pfam"]: r for r in read(DECISION / "headers.csv")}
    candidates = {r["pfam"]: r for r in families if r["passes"] == "1"}
    check(len(families) == 120 and len(candidates) == 79 and headers.keys() == candidates.keys(), "roster")
    intervals, segments, release = defaultdict(list), defaultdict(list), defaultdict(list)
    for r in read(REPORT / "intervals.csv"):
        intervals[r["pfam"], r["pdb"], r["auth_chain"]].append(r)
    for r in unpack("segments.csv.gz"):
        segments[r["pdb"], r["auth_chain"], r["accession"]].append(r)
    for r in read(DECISION / "release.csv"):
        release[r["pfam"], r["accession"]].append(r)
    audits = []
    for pf, r in sorted(candidates.items()):
        h = headers[pf]
        check(all(r[k] == h[k] for k in ("pdb", "auth_chain", "label_chain", "accession", "method")), pf)
        check(int(h["absent_conflicts"]) == int(h["author_mismatches"]) == 0, pf)
        if r["resolution"]:
            check(float(r["resolution"]) in [float(x) for x in h["header_resolution"].split()], pf)
        runs = segments[r["pdb"], r["auth_chain"], r["accession"]]
        source = release[pf, r["accession"]]
        dom = intervals[pf, r["pdb"], r["auth_chain"]]
        check(len(dom) == int(r["intervals"]) and sum(int(i["span"]) for i in dom) == int(h["label_count"]), pf)
        check(sum(int(i["observed_ca"]) for i in dom) == int(h["ca_count"]) ==
              int(h["label_count"]) - int(h["header_missing"]), pf)
        for i in dom:
            # Compare observed positions on the UniProt axis, without joining separated repeats.
            covered = set()
            for run in runs:
                a, b, c, d = (int(run[k]) for k in ("label_start", "label_end", "uniprot_start", "uniprot_end"))
                check(b - a == d - c, pf)
                lo, hi = max(a, int(i["label_start"])), min(b, int(i["label_end"]))
                covered.update(range(c + lo - a, c + hi - a + 1))
            check(len(covered) == int(i["observed_ca"]), (pf, "observed positions"))
            evidence = []
            for entry in source:
                lo, hi = int(entry["start"]), int(entry["end"])
                overlap = len(covered.intersection(range(lo, hi + 1)))
                evidence.append((overlap / max(len(covered), hi-lo+1), overlap, lo, hi, entry["versioned"]))
            fraction, overlap, lo, hi, version = max(evidence, default=(None, 0, "", "", ""))
            classification = ("absent" if not source else "supported" if fraction >= .8 else "limited")
            audits.append(dict(pfam=pf, pdb=r["pdb"], chain=r["auth_chain"], interval=i["interval"],
                               source=r["accession"], observed=len(covered), first=min(covered), last=max(covered),
                               archived=version, archived_start=lo, archived_end=hi, overlap=overlap,
                               reciprocal=fraction, status=classification))
    return families, headers, audits


def decide():
    families, headers, audits = source_audit()
    _, seeds = panel()
    ambiguous = {r["pfam"] for r in seeds if r["eligible"] != "1"}
    decisions = []
    for r in families:
        pf = r["pfam"]
        h = headers.get(pf, {})
        flags = r["flags"].split()
        shared = [x for x in seeds if x["source"] == r["accession"] and x["eligible"] == "1"]
        evidence = [x["status"] for x in audits if x["pfam"] == pf]
        reason = r["status"]
        group = "sequence_only"
        if r["passes"] == "1":
            check(bool(shared) == bool(int(r["seed_source"])), pf)
            if r["status"] == "span_review":
                reason = "domain_span"
            elif h["header_accession_ca"] != h["ca_count"]:
                reason = "source_conflict"
            elif h["differences"]:
                reason = "construct_difference"
            elif "seed_source" in flags:
                group, reason = "sensitivity", "seed_source"
            elif "resolution" in flags:
                group, reason = "sensitivity", "resolution"
            elif pf in ambiguous:
                group, reason = "sensitivity", "nonstandard_seed"
            elif set(evidence) != {"supported"}:
                group, reason = "sensitivity", "release_unconfirmed"
            else:
                group, reason = "main", "accepted"
        decisions.append(dict(pfam=pf, name=r["name"], group=group, reason=reason, inventory=r["status"],
                              original_review=r["review"], flags=r["flags"], depth_band=r["depth_band"],
                              length_band=r["length_band"], pdb=r["pdb"], auth_chain=r["auth_chain"],
                              label_chain=r["label_chain"], accession=r["accession"], method=r["method"],
                              resolution=r["resolution"], intervals=r["intervals"], model=1 if h else "",
                              representative=h.get("representative", ""), evidence=" ".join(evidence),
                              edits=h.get("differences", ""), shared_folds=" ".join(x["fold"] for x in shared),
                              nonstandard_seed=int(pf in ambiguous), pilot=int(pf in PILOT),
                              equal_length_splits=r["equal_length_splits"]))
    return decisions, audits


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    decisions, audits = decide()
    print(Counter(r["group"] for r in decisions), Counter(r["status"] for r in audits))
    for name, rows in (("decisions", decisions), ("overlap", audits)):
        save(DECISION / (name + ".csv"), table(rows), args.create)
    print("Reference decisions and interval checks verified.")

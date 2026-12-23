"""Verify and summarize the experimental reference inventory offline from the reduced snapshot."""

import argparse
import gzip
import json
from collections import Counter, defaultdict
from statistics import median

from reference_sources import DATA, OUT, REPORT, candidates, check, digest, panel, rank, read, save, table, unpack
from reference_followup import FOLLOW, remaining, segment_index


def inspect(link, record, phase, order, segments, size):
    pf, pdb, auth = link["pfam"], link["pdb"], link["auth_chain"]
    observed = {x for a, b in segments[pdb, auth, link["accession"]] for x in range(a, b + 1)}
    maps = sorted(record["maps"], key=lambda m: m["start"]["residue_number"])
    check(len({m["struct_asym_id"] for m in maps}) == 1, (pf, pdb, auth, "ambiguous chain"))
    common = dict(pfam=pf, phase=phase, rank=order, pdb=pdb, auth_chain=auth, accession=link["accession"],
                  seed_source=int(link["seed_source"]), method=link["method"], resolution=link["resolution"])
    domains = []
    previous = 0
    for i, m in enumerate(maps, 1):
        asym = m["struct_asym_id"]
        chain = record["chains"][asym]
        check(m["chain_id"] == auth and chain["entities"] == [m["entity_id"]], (pf, pdb, auth))
        a, b = m["start"]["residue_number"], m["end"]["residue_number"]
        check(previous < a <= b, (pf, pdb, a, b))
        previous = b
        domain = set(range(a, b + 1))
        present = domain.intersection(chain["positions"])
        start = chain["author_ids"][str(min(present))] if present else ""
        end = chain["author_ids"][str(max(present))] if present else ""
        discordant = len(present ^ (domain & observed))
        domains.append(dict(**common, label_chain=asym, model=1, interval=i, label_start=a, label_end=b,
                            first_observed_auth=start, last_observed_auth=end, span=len(domain),
                            observed_ca=len(present), modified_ca=len(present.intersection(chain["modified"])),
                            mapping=float(m["coverage"]), observed_fraction=len(present) / len(domain),
                            disagreement=discordant, span_over_median=len(domain) / size,
                            map_sha256=record["map_sha256"], atom_rows_sha256=chain["atom_rows_sha256"]))
    mapping = min([float(link["coverage"])] + [x["mapping"] for x in domains])
    fraction = min(x["observed_fraction"] for x in domains)
    ratio_flag = any(not .8 <= x["span_over_median"] <= 1.25 for x in domains)
    discordance = sum(x["disagreement"] for x in domains)
    verdict = ("partial_mapping" if mapping < .8 else "sparse_coordinates" if fraction < .8 else
               "review_disagreement" if discordance else "candidate")
    review = dict(**common, label_chain=maps[0]["struct_asym_id"], intervals=len(domains), min_mapping=mapping,
                  min_observed=fraction, span_flag=int(ratio_flag), disagreement=discordance, verdict=verdict)
    return review, domains


def inventory():
    snapshot = {
        "bulk.csv": "6aa60030a3883c8caece20305341eb9f87d0945790e2f8b5073c0029a799fb65",
        "followup.csv": "04d5454c268857e4a92e00b903f73d73212c21caadbda2ffb43d838ed666b8b2",
        "links.csv.gz": "020deb282c58ecff586d380d1bb5c3efedb88a0174a134756b8c6d56a8337497",
        "observations.json.gz": "0a3235914b9e4c112baf4f3c945f86abea7a3b257f8b01a878a93f58d3dd7a5a",
        "seed.csv.gz": "13d1c33c00ab5e82731844b60ec18262487df59b0c5dac38ccd21f8227615f2a",
        "segments.csv.gz": "03069c94cdf146b157fa0955e0db0db48da4a78ee614fad3fb57511fa603ff0c",
    }
    for name, expected_hash in snapshot.items():
        check(digest(DATA / name) == expected_hash, name)
    panel_rows, natural = panel()
    choices = candidates()
    records = json.loads(gzip.decompress((DATA / "observations.json.gz").read_bytes()))
    check(set(records) == set(panel_rows), "incomplete inventory")
    segments = segment_index()
    links, lengths, tests = defaultdict(list), defaultdict(list), defaultdict(list)
    for r in unpack("links.csv.gz"):
        links[r["pfam"]].append(r)
    for r in natural:
        if r["eligible"] == "1":
            lengths[r["pfam"]].append(int(r["length"]))
    for r in read(OUT / "length-check/coverage.csv"):
        tests[r["family"]].append(r)
    follow = read(DATA / "followup.csv")
    expected = remaining()
    check(set(expected) == FOLLOW, "follow-up panel")
    # Verify the summary for every follow-up link, including those screened out before coordinate checks.
    ordered = [r for pf in sorted(expected) for r in expected[pf]]
    for link, row in zip(ordered, follow, strict=True):
        check(all(row[key] == value for key, value in link.items()), "follow-up link")
        spans = [tuple(map(int, pair.split("-"))) for pair in row["spans"].split()]
        runs = segments[row["pdb"], row["auth_chain"], row["accession"]]
        obs = {i for u, v in runs for i in range(u, v + 1)}
        fraction = min(sum(k in obs for k in range(a, b + 1)) / (b - a + 1) for a, b in spans)
        check(fraction == float(row["min_segment_fraction"]), "follow-up coverage")
        check(int(row["possible"]) == (fraction >= .8 and float(row["min_mapping"]) >= .8), row["pdb"])
    families, attempts, intervals, missing = [], [], [], []
    for pf, meta in sorted(panel_rows.items()):
        size = median(lengths[pf])
        options = choices.get(pf, [])
        checked, passed = set(), []
        def examine(r, phase, order):
            key = r["pdb"] + "/" + r["auth_chain"]
            if key in checked:
                return
            checked.add(key)
            report, domains = inspect(r, records[pf][key], phase, order, segments, size)
            attempts.append(report)
            intervals.extend(domains)
            if report["verdict"] == "candidate":
                passed.append(report)
        for order, r in enumerate(options, 1):
            examine(r, "initial", order)
            if passed:
                break
        initial = int(bool(passed))
        if pf in FOLLOW:
            check(not passed or passed[0]["span_flag"], "unexpected follow-up")
            extra = sorted((x for x in follow if x["pfam"] == pf and int(x["possible"])), key=rank)
            for order, r in enumerate(extra, 1):
                examine(r, "extended", order)
        pick = next((item for item in passed if not item["span_flag"]), passed[0] if passed else None)
        if not options:
            interpro = records[pf]
            check(interpro["status"] in (200, 204), pf)
            missing.append(dict(pfam=pf, name=meta["name"], url=interpro["url"], status=interpro["status"],
                                entries=interpro["count"], examples=" ".join(interpro["examples"])))
            status = "fragment_only" if interpro["count"] else "no_link"
        elif pick:
            status = "span_review" if pick["span_flag"] else "candidate"
        else:
            status = "partial_mapping" if float(options[0]["coverage"]) < .8 else "sparse_coordinates"
        checks = tests[pf]
        check(len(checks) == 5 and sum(int(r["held"]) for r in checks) == len(lengths[pf]), pf)
        equal = sum(int(r["same_length"]) > 0 for r in checks)
        flags = []
        if pick:
            if pick["seed_source"]:
                flags.append("seed_source")
            if pick["intervals"] > 1:
                flags.append("multiple_intervals")
            if pick["span_flag"]:
                flags.append("span")
            if "NMR" in pick["method"]:
                flags.append("conformer")
        select = ["pdb", "auth_chain", "label_chain", "accession", "method", "resolution", "intervals",
                  "min_mapping", "min_observed", "seed_source"]
        families.append(dict(pfam=pf, name=meta["name"], depth=meta["depth"], depth_band=meta["depth_band"],
                             length_band=meta["length_band"], eligible_median=size, eligible=len(lengths[pf]),
                             equal_length_splits=equal, linked_entries=len({r["pdb"] for r in links[pf]}),
                             initial=initial, checked_chains=len(checked), passes=int(bool(pick)), status=status,
                             flags=" ".join(flags), **{key: pick[key] if pick else "" for key in select}))
    # These two extra flags support manual review only. They never change selection or coverage.
    reuse = Counter(r["pdb"] for r in families if r["passes"])
    for r in families:
        flags = r["flags"].split()
        if r["passes"] and reuse[r["pdb"]] > 1:
            flags.append("shared_entry")
        if r["resolution"] and float(r["resolution"]) > 3.5:
            flags.append("resolution")
        r["flags"] = " ".join(flags)
        r["review"] = ("check_reference" if flags else "routine") if r["passes"] else "no_candidate"
        r["pdb_url"] = "https://www.rcsb.org/structure/" + r["pdb"].upper() if r["passes"] else ""
    return families, attempts, intervals, missing


def summary(families):
    groups = []
    for depth in ("20-50", "51-100", "all"):
        for band in ("short", "medium", "long", "all"):
            rows = [r for r in families if depth in (r["depth_band"], "all") and band in (r["length_band"], "all")]
            passing = [r for r in rows if r["passes"]]
            compatible = [r for r in passing if r["status"] == "candidate"]
            groups.append(dict(depth=depth, length=band, families=len(rows),
                               linked=sum(r["linked_entries"] > 0 for r in rows),
                               initial=sum(r["initial"] for r in rows), passes=len(passing),
                               span_compatible=len(compatible),
                               routine=sum(r["review"] == "routine" for r in compatible),
                               compatible_match_any=sum(r["equal_length_splits"] > 0 for r in compatible),
                               compatible_match_all=sum(r["equal_length_splits"] == 5 for r in compatible),
                               no_seed_overlap=sum(not r["seed_source"] for r in passing),
                               match_any=sum(r["equal_length_splits"] > 0 for r in passing),
                               match_all=sum(r["equal_length_splits"] == 5 for r in passing),
                               pass_90=sum(min(r["min_observed"], r["min_mapping"]) >= .9 for r in passing),
                               pass_95=sum(min(r["min_observed"], r["min_mapping"]) >= .95 for r in passing),
                               pass_100=sum(min(r["min_observed"], r["min_mapping"]) >= 1 for r in passing)))
    return groups


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true", help="write missing reports, never replace them")
    args = parser.parse_args()
    families, attempts, intervals, missing = inventory()
    print(Counter(r["status"] for r in families))
    print(len(attempts), "chain checks", len(intervals), "intervals")
    print(summary(families)[-1])
    print("disagreements", sum(r["disagreement"] for r in intervals))
    for name, rows in [("families", families), ("candidates", attempts), ("intervals", intervals),
                       ("unlinked", missing), ("summary", summary(families))]:
        save(REPORT / (name + ".csv"), table(rows), args.create)
    print("All five reports verified.")

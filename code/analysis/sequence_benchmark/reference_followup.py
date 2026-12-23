"""Check the other chains in families with low coordinate coverage or an unusual domain span."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from reference_api import MAPPING, chain_maps, fetch, paths
from reference_sources import check, panel, rank, unpack

# These families were identified only after the three-entry screen.
FOLLOW = set(("PF01442 PF04874 PF05349 PF05672 PF06246 PF06448 PF06464 PF07064 PF07850 "
              "PF12295 PF12317 PF14484 PF04086").split())


def remaining():
    other = defaultdict(list)
    seen = set()
    for r in sorted(unpack("links.csv.gz"), key=rank):
        key = r["pfam"], r["pdb"], r["auth_chain"], r["accession"]
        if r["pfam"] in FOLLOW and float(r["coverage"]) >= .8 and key not in seen:
            other[r["pfam"]].append(r)
            seen.add(key)
    return other


def segment_index():
    segments = defaultdict(list)
    for s in unpack("segments.csv.gz"):
        segments[s["pdb"], s["auth_chain"], s["accession"]].append((int(s["label_start"]), int(s["label_end"])))
    return segments


def summary(r, maps, segments, median):
    obs = {i for a, b in segments[r["pdb"], r["auth_chain"], r["accession"]] for i in range(a, b + 1)}
    ranges = [(m["start"]["residue_number"], m["end"]["residue_number"]) for m in maps]
    fractions = [len(obs.intersection(range(a, b + 1))) / (b - a + 1) for a, b in ranges]
    covered = min(fractions, default=0)
    reported = min([float(r["coverage"])] + [m["coverage"] for m in maps])
    comparable = bool(maps) and all(.8 <= (b - a + 1) / median <= 1.25 for a, b in ranges)
    return dict(**r, spans=" ".join(f"{a}-{b}" for a, b in ranges), min_mapping=reported,
                min_segment_fraction=covered, similar_span=int(comparable),
                possible=int(reported >= .8 and covered >= .8 and len({m["struct_asym_id"] for m in maps}) == 1))


def screen(folder, network=False):
    families, _ = panel()
    rows = remaining()
    if network:
        pdbs = sorted({r["pdb"] for lst in rows.values() for r in lst})
        def retrieve(pdb):
            check(len(pdb) == 4 and pdb.isalnum(), pdb)
            fetch(folder / (pdb + ".json"), MAPPING.format(pdb))
        with ThreadPoolExecutor(max_workers=2) as pool:
            for i, _ in enumerate(pool.map(retrieve, pdbs), 1):
                if i % 40 == 0:
                    print(i, "of", len(pdbs), "mappings", flush=True)
    segments = segment_index()
    data = []
    for pf, links in sorted(rows.items()):
        for row in links:
            maps = chain_maps(folder, row)
            item = summary(row, maps, segments, float(families[pf]["median_length"]))
            data.append(item)
            if item["possible"] and network:
                fetch(*paths(folder, row["pdb"], maps[0]["struct_asym_id"]))
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    data = screen(args.folder, args.fetch)
    print(len(data), "links", sum(r["possible"] for r in data), "for coordinate review")

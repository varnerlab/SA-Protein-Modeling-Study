"""Fetch public header-only PDB metadata for the already selected references."""

import argparse
import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from reference_api import fetch
from reference_sources import REPORT, check, read

URL = "https://files.rcsb.org/header/{}.cif"


def selected():
    rows = [r for r in read(REPORT / "families.csv") if r["passes"] == "1"]
    check(len(rows) == 79 and len({r["pfam"] for r in rows}) == 79, "inventory changed")
    return rows


def headers(folder):
    folder.mkdir(exist_ok=True, parents=True)
    def retrieve(pdb):
        check(re.fullmatch("[0-9a-z]{4}", pdb), pdb)
        fetch(folder / (pdb + ".cif"), URL.format(pdb))
    with ThreadPoolExecutor(max_workers=2) as pool:
        for i, _ in enumerate(pool.map(retrieve, sorted({r["pdb"] for r in selected()})), 1):
            if i % 10 == 0:
                print(i, "entries", flush=True)
    print(i, "headers checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    headers(parser.parse_args().folder)

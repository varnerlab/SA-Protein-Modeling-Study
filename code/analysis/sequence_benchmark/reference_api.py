"""Cache only public, read-only lookups for the fixed reference inventory in a scratch folder."""

import argparse
import json
import re
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from reference_sources import candidates, check, panel

MAPPING = "https://www.ebi.ac.uk/pdbe/api/mappings/pfam/{}"
INTERPRO = "https://www.ebi.ac.uk/interpro/api/structure/pdb/entry/pfam/{}/?page_size=3"
MODEL = ("https://models.rcsb.org/v1/{}/atoms?label_asym_id={}&label_atom_id=CA&model_nums=1"
         "&encoding=cif&copy_all_categories=false")


def fetch(file, url, empty=False):
    if file.is_file():
        return
    for attempt in range(3):
        time.sleep(.30 + attempt * 2)
        response = subprocess.run(["curl", "-L", "--http1.1", "-sS", "--max-time", "50",
                                   "--proto", "=https", "-w", "\n%{http_code}", url], capture_output=True)
        body, _, status = response.stdout.rpartition(b"\n")
        if response.returncode == 0 and status == b"200" and body.startswith((b"{", b"data_")):
            file.write_bytes(body)
            return
        if empty and status == b"204" and response.returncode == 0:
            file.write_bytes(b'{"status":204}')
            return
        print(file.name, "retry", response.returncode, status, flush=True)
    raise RuntimeError(file.name)


def chain_maps(folder, r, network=False):
    pdb, auth, family = r["pdb"], r["auth_chain"], r["pfam"]
    check(re.fullmatch("[0-9a-z]{4}", pdb), pdb)
    path = folder / (pdb + ".json")
    if network:
        fetch(path, MAPPING.format(pdb))
    pfam = json.loads(path.read_bytes())[pdb]["Pfam"].get(family, {})
    return [m for m in pfam.get("mappings", []) if m["chain_id"] == auth]


def paths(folder, pdb, asym):
    check(re.fullmatch("[0-9A-Za-z]+", asym), asym)
    return folder / (pdb + "_" + asym.encode().hex() + ".cif"), MODEL.format(pdb, asym)


def query(folder, item):
    family, r = item
    try:
        if r is None:
            check(re.fullmatch("PF[0-9]{5}", family), family)
            fetch(folder / (family + ".json"), INTERPRO.format(family), True)
        else:
            maps = chain_maps(folder, r, True)
            for asym in sorted({m["struct_asym_id"] for m in maps}):
                fetch(*paths(folder, r["pdb"], asym))
    except Exception as error:
        print(family, str(error), flush=True)
        return False
    return True


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--rank", type=int, choices=(1, 2, 3), default=1)
    parser.add_argument("--families", nargs="+")
    args = parser.parse_args()
    args.folder.mkdir(parents=True, exist_ok=True)
    families, _ = panel()
    choices = candidates()
    queue = []
    for family in sorted(args.families or families):
        check(family in families, family)
        options = choices.get(family, [])
        if len(options) >= args.rank:
            queue.append((family, options[args.rank - 1]))
        elif not options and args.rank == 1:
            queue.append((family, None))
    with ThreadPoolExecutor(max_workers=2) as pool:
        complete = 0
        for i, ok in enumerate(pool.map(lambda item: query(args.folder, item), queue), 1):
            complete += ok
            if i % 20 == 0:
                print(complete, "of", i, "finished", flush=True)
        check(complete == len(queue), "retry incomplete lookups")
        print(complete, "lookups complete")

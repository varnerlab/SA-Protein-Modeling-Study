"""Read the archived inputs and keep this audit separate from the submitted tables."""

import csv
import hashlib
import io
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
CODE = ROOT / "code"
SEEDS = CODE / "pfam-families/data"
BASELINES = CODE / "baselines/data"
STRUCTURES = CODE / "structure-validation"
OUT = ROOT / "reviews/evidence-audit/data"
ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
INPUTS = {}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def read(path):
    content = path.read_bytes()
    INPUTS[str(path.relative_to(ROOT))] = hashlib.sha256(content).hexdigest()
    return content.decode()


def table(path):
    return list(csv.DictReader(io.StringIO(read(path))))


def families():
    rows = table(SEEDS / "pfam_family_summary.csv")
    require(len(rows) == len({r["PfamID"] for r in rows}) == 8, "Family inventory changed")
    return rows


def fasta(path, *, duplicate_names=False):
    pairs = []
    for record in read(path).split(">")[1:]:
        header, *lines = record.strip().splitlines()
        seq = "".join(lines).upper()
        require(seq and set(seq) <= set(ALPHABET + "B.-~"), f"Check residues in {path}")
        pairs.append((header, seq))
    require(pairs and (duplicate_names or len(pairs) == len(dict(pairs))),
            f"Missing or duplicate identifiers in {path}")
    return pairs


def residues(seq):
    return "".join(c for c in seq if c in ALPHABET)


def save(name, rows):
    OUT.mkdir(parents=True, exist_ok=True)
    dest = OUT / f"{name}.csv"
    with dest.with_suffix(".tmp").open("w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    dest.with_suffix(".tmp").replace(dest)


def provenance(name):
    save(name + "_inputs", [dict(file=k, sha256=v) for k, v in sorted(INPUTS.items())])

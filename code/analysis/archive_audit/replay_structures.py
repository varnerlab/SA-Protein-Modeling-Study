"""Replay the 32 historical rows, retaining every observation and exact AF2 match."""

import hashlib
import math
import re
import statistics as st
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

from records import (ALPHABET, INPUTS, ROOT, SEEDS, STRUCTURES, fasta, provenance,
                     read, require, residues, save, table)

TM = STRUCTURES / "bin/TMalign"
NAMES = {"SA generation": "sa_generation", "SA retrieval": "sa_retrieval",
         "Stored": "stored", "Bootstrap": "bootstrap"}
ONE = dict(zip("ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
               ALPHABET, strict=True))
TOL = 1e-8


def one(paths):
    found = list(paths)
    require(len(found) == 1, f"Expected one file, found {found}")
    return found[0]


def observations(rows):
    for row in rows:
        k, method, n = row["PfamID"], row["Method"], int(row["N"])
        directory = STRUCTURES / "data" / k
        reference = one((directory / "reference").glob("????_?.pdb"))
        read(reference)
        category = NAMES[method]
        folder = directory / "structures" / category
        require(len(list(folder.glob("*.pdb"))) == n, str(folder))

        # The archive has no separate bootstrap FASTA. Check membership in the stored set.
        stored = {residues(s) for _, s in fasta(SEEDS / k / "stored_sequences.fasta")}
        if category == "bootstrap":
            expected = [(f"bootstrap_{i+1}", None) for i in range(n)]
        else:
            expected = fasta(SEEDS / k / f"{category}_sequences.fasta")[:50]
        require(len(expected) == n, str(folder))
        for i, (name, seq) in enumerate(expected):
            pdb = folder / (re.sub(r"[/\\ ]", "_", name) + ".pdb")
            yield (row, "ESMFold", i, pdb, reference, {residues(seq)} if seq else stored, "")

        if category not in ("sa_generation", "stored"):
            continue
        inputs = fasta(STRUCTURES / "colabfold_input" / k / f"{category}.fasta")
        require(len(inputs) == n, f"AF2 input count for {k} {category}")
        for i, (name, seq) in enumerate(inputs):
            require(seq == residues(expected[i][1]), f"Unpaired AF2 input {name}")
            # Match the complete identifier including its delimiter, never a numeric prefix.
            pattern = name + "_unrelaxed_rank_001_*.pdb"
            pdb = one((directory / f"af2_{category}").glob(pattern))
            copies = list((STRUCTURES / "colabfold_output" / k / category).glob(pattern))
            if copies:
                require(read(one(copies)) == read(pdb), f"Conflicting AF2 copies for {name}")
            yield (row, "AF2", i, pdb, reference, {seq}, "both" if copies else "data only")


def replay(job):
    row, predictor, i, path, ref, allowed, copies = job
    atoms = [line for line in read(path).splitlines() if line.startswith("ATOM ")]
    ca = [line for line in atoms if line[12:16].strip() == "CA"]
    sequence = "".join(ONE[line[17:20]] for line in ca)
    require(sequence in allowed, f"Coordinate sequence mismatch in {path}")
    scale = 100 if predictor == "ESMFold" else 1
    confidence = st.mean(float(line[60:66]) for line in atoms) * scale
    require(0 <= confidence <= 100, f"Unexpected confidence scale in {path}")

    # Use the original argument order and five-place output, without compact formatting.
    args = [TM, path, ref]
    output = subprocess.check_output([p.relative_to(ROOT) for p in args], cwd=ROOT, text=True)
    tm = float(one(re.findall(r"TM-score=\s*([\d.]+).*?Chain_2", output)))
    require(0 <= tm <= 1, f"Unexpected TM-score in {path}")
    chain = i // 5 + 1 if row["Method"].startswith("SA ") else ""
    return dict(family=row["Family"], method=row["Method"], predictor=predictor, index=i+1,
                sa_chain=chain, file=str(path.relative_to(ROOT)), reference=str(ref.relative_to(ROOT)),
                af2_copies=copies, sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),
                plddt_all_atoms=confidence, tm_whole_chain=tm)


def run():
    INPUTS[str(TM.relative_to(ROOT))] = hashlib.sha256(TM.read_bytes()).hexdigest()
    history = table(STRUCTURES / "results/structure_validation_results.csv")
    keys = {(r["Family"], r["Method"]) for r in history}
    require(len(history) == len(keys) == 32, "Expected 32 historical summaries")
    jobs = list(observations(history))
    with ThreadPoolExecutor(max_workers=4) as pool:
        data = list(pool.map(replay, jobs))
    require(len({r["file"] for r in data}) == len(data), "Repeated observation file")
    groups = defaultdict(list)
    for obs in data:
        groups[obs["family"], obs["method"], obs["predictor"]].append(obs)

    checks = []
    for row in history:
        key = row["Family"], row["Method"]
        group = groups[*key, "ESMFold"]
        n = len(group)
        check = dict(family=key[0], method=key[1], n=n)
        require(n == int(row["N"]), key)
        for field, label, cutoff, fraction in [
            ("plddt_all_atoms", "pLDDT", 70, "pLDDT_gt70"),
            ("tm_whole_chain", "TM", 0.5, "TM_gt05"),
        ]:
            values = [r[field] for r in group]
            measures = {label+"_mean": st.mean(values), label+"_se": st.stdev(values)/math.sqrt(n)}
            for column, observed in measures.items():
                delta = abs(observed - float(row[column]))
                require(delta <= TOL, (key, column, delta))
                check[column+"_error"] = delta
            count = sum(x > cutoff for x in values)
            require(abs(count - n * float(row[fraction])) < 1e-10, (key, fraction))
            check[fraction+"_n"] = count
        checks.append(check)

    esm = [r for r in data if r["predictor"] == "ESMFold"]
    af2 = [r for r in data if r["predictor"] == "AF2"]
    unique = len({r["sequence_sha256"] for r in esm})
    require((len(esm), unique, len(af2)) == (1576, 1272, 776), "Unexpected inventory")
    for obs in af2:
        paired = groups[obs["family"], obs["method"], "ESMFold"][obs["index"]-1]
        require(obs["sequence_sha256"] == paired["sequence_sha256"], "Pairing error")
    save("historical_observations", data)
    save("gate_a", checks)
    provenance("structure")
    print(f"Reproduced {len(checks)} rows from {len(esm)} observations, {unique} distinct inputs.")
    print(f"Verified {len(af2)} AF2 pairs. Data-only files", [r["file"] for r in af2 if r["af2_copies"] == "data only"])


if __name__ == "__main__":
    run()

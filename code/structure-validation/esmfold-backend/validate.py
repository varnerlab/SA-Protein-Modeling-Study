"""Shared parsing and validation for the local ESMFold backend.

Before this module existed the repository held five separate implementations of the
three-letter residue lookup and the B-factor parse, in replay_structures.py,
backend_check.py, make_manifest.py, fold.py and compare_gateb.py. They disagreed on three
details that each silently change a result: whether an unknown residue raises or becomes an
`X`, whether a short ATOM record is skipped, and whether the returned confidence is on the
0-1 or the 0-100 scale. Every parse in the backend now goes through this module so those
answers are given once.

The functions here raise `PdbError` rather than returning a partial result. A prediction
that cannot be parsed with certainty is a failure to record, not a value to average.
"""

import hashlib
import math

# The alphabet run_structure_validation.jl kept when it cleaned sequences for the API.
AA_ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWY")

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

# A predicted structure whose mean confidence falls outside this range in points is not a
# plausible ESMFold output and is treated as a corrupt file rather than a weak prediction.
PLAUSIBLE_MEAN_PLDDT_POINTS = (10.0, 100.0)


class PdbError(Exception):
    """Raised when a PDB file is absent, malformed, or not the structure expected."""


def sha256_text(text):
    """Return the hex SHA-256 digest of a string."""
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sha256_file(path, chunk_bytes=1 << 20):
    """Return the hex SHA-256 digest of a file, read in chunks to bound memory use."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_bytes), b""):
            digest.update(chunk)
    return digest.hexdigest()


def clean_sequence(sequence):
    """Apply the historical cleaning rule and report what it removed.

    run_structure_validation.jl applied `filter(c -> c in AA_ALPHABET, uppercase(seq))`
    before every API call. Returning the removed characters alongside the cleaned sequence
    lets a caller refuse to fold an input that lost residues it did not expect to lose.
    """
    upper = sequence.upper()
    kept = "".join(c for c in upper if c in AA_ALPHABET)
    removed = sorted({c for c in upper if c not in AA_ALPHABET})
    return kept, removed


def parse_atoms(text, source="<string>"):
    """Parse the ATOM records of a single-model, single-chain predicted structure.

    Returns a list of dictionaries, one per ATOM record, in file order. Anything that would
    make the residue order or the confidence values ambiguous raises PdbError: more than one
    model or chain, an alternate location indicator, an insertion code, a truncated record,
    an unparseable number, or a non-finite coordinate.
    """
    atoms = []
    models = 0
    for number, line in enumerate(text.split("\n"), start=1):
        if line.startswith("MODEL"):
            models += 1
            if models > 1:
                raise PdbError(f"{source}: more than one MODEL record")
            continue
        if not line.startswith("ATOM"):
            continue
        if len(line) < 66:
            raise PdbError(f"{source}: ATOM record on line {number} is {len(line)} columns, needs 66")

        altloc = line[16]
        if altloc not in (" ", "A"):
            raise PdbError(f"{source}: alternate location {altloc!r} on line {number}")
        icode = line[26]
        if icode != " ":
            raise PdbError(f"{source}: insertion code {icode!r} on line {number}")

        try:
            x, y, z = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            bfactor = float(line[60:66])
            resseq = int(line[22:26])
        except ValueError as error:
            raise PdbError(f"{source}: unparseable number on line {number}: {error}") from error

        if not all(math.isfinite(v) for v in (x, y, z, bfactor)):
            raise PdbError(f"{source}: non-finite value on line {number}")

        atoms.append({
            "name": line[12:16].strip(),
            "resname": line[17:20].strip(),
            "chain": line[21],
            "resseq": resseq,
            "bfactor": bfactor,
            # The coordinates were parsed only to check that they were finite and were then
            # discarded, which is why nothing downstream could examine the geometry. A cache
            # of files whose every atom sat at the origin passed every check and completed
            # the whole frozen panel.
            "x": x,
            "y": y,
            "z": z,
        })

    if not atoms:
        raise PdbError(f"{source}: contains no ATOM records")
    chains = {a["chain"] for a in atoms}
    if len(chains) != 1:
        raise PdbError(f"{source}: {len(chains)} chains present, expected 1: {sorted(chains)}")
    return atoms


def residues(atoms, source="<string>"):
    """Group parsed atoms into residues and check that the numbering is contiguous.

    ESMFold writes one chain numbered from 1 with no gaps. A gap here would mean residues
    are missing, which would silently shorten the reconstructed sequence.
    """
    ordered = []
    for atom in atoms:
        if not ordered or atom["resseq"] != ordered[-1]["resseq"]:
            ordered.append({"resseq": atom["resseq"], "resname": atom["resname"], "atoms": []})
        elif atom["resname"] != ordered[-1]["resname"]:
            raise PdbError(
                f"{source}: residue {atom['resseq']} has two names, "
                f"{ordered[-1]['resname']} and {atom['resname']}"
            )
        ordered[-1]["atoms"].append(atom)

    expected = list(range(ordered[0]["resseq"], ordered[0]["resseq"] + len(ordered)))
    actual = [r["resseq"] for r in ordered]
    if actual != expected:
        raise PdbError(f"{source}: residue numbering is not contiguous, starts {actual[:6]}")

    missing_ca = [r["resseq"] for r in ordered if sum(a["name"] == "CA" for a in r["atoms"]) != 1]
    if missing_ca:
        raise PdbError(
            f"{source}: {len(missing_ca)} residues without exactly one CA, first at {missing_ca[0]}"
        )
    return ordered


def sequence_of(ordered, source="<string>"):
    """Return the one-letter sequence, raising on any residue outside the standard twenty.

    make_manifest.py previously substituted `X` for an unknown residue, which the historical
    cleaning rule then deleted, so a damaged file could become a different and perfectly
    foldable protein while keeping its archive identifiers. An unknown residue is an error.
    """
    unknown = sorted({r["resname"] for r in ordered if r["resname"] not in THREE_TO_ONE})
    if unknown:
        raise PdbError(f"{source}: non-standard residues present: {unknown}")
    return "".join(THREE_TO_ONE[r["resname"]] for r in ordered)


def plddt_points(atoms, source="<string>"):
    """Return all-atom and alpha-carbon confidence in points on the 0-100 scale.

    Both the archived API files and the Transformers backend store confidence in the
    B-factor column on the 0-1 scale. The scale is decided here from the maximum value
    rather than from the mean. The previous rule, rescaling when the mean fell below 1.5,
    used a statistic that a very low-confidence structure could approach from either side,
    and it was applied independently to the two members of a pair, so one could be rescaled
    while the other was not. The maximum separates the two conventions sharply: a real
    prediction on the 0-1 scale has a maximum below 1, and one already in points does not.
    """
    values = [a["bfactor"] for a in atoms]
    low, high = min(values), max(values)
    if low < 0.0:
        raise PdbError(f"{source}: negative confidence {low}")
    if high <= 1.0:
        scale = 100.0
    elif high <= 100.0:
        scale = 1.0
    else:
        raise PdbError(f"{source}: confidence {high} exceeds the 0-100 range")

    all_atoms = [v * scale for v in values]
    alpha_carbons = [a["bfactor"] * scale for a in atoms if a["name"] == "CA"]
    mean = sum(all_atoms) / len(all_atoms)
    floor, ceiling = PLAUSIBLE_MEAN_PLDDT_POINTS
    if not floor <= mean <= ceiling:
        raise PdbError(f"{source}: mean confidence {mean:.3f} points is outside {floor}-{ceiling}")
    return all_atoms, alpha_carbons


# A predicted residue always carries its backbone. Across 76,449 residues of real output from
# this backend every residue had all four, the smallest residue carried exactly these four, and
# the largest carried fourteen atoms.
BACKBONE = ("N", "CA", "C", "O")

# Consecutive alpha carbons of a bonded pair. Real output from this backend spans 2.8805 to
# 4.2819 angstroms over those same residues, so these bounds clear the observed range by about
# nine tenths of an angstrom below and seven tenths above. They are wide on purpose: the job of
# this check is to reject the physically impossible, not to grade a structure.
CA_STEP_ANGSTROM = (2.0, 5.0)


def geometry(atoms, source="<string>", require_backbone=False):
    """Measure the backbone geometry, and when asked, require it to be possible.

    Returns the shortest and longest distance between the alpha carbons of consecutively
    numbered residues. Residues whose numbering is not consecutive are skipped, because a
    cropped reference structure has gaps where residues were unresolved and the two sides of
    a gap are not bonded.

    require_backbone is off by default because `measure` is also used to read cropped
    reference structures, which hold alpha carbons alone. It is on for predictions, where a
    missing backbone atom means the file is not output from this backend.
    """
    residues_seen = {}
    for atom in atoms:
        residues_seen.setdefault(atom["resseq"], {})[atom["name"]] = (
            atom["x"], atom["y"], atom["z"]
        )
    numbers = sorted(residues_seen)

    if require_backbone:
        incomplete = [n for n in numbers
                      if any(name not in residues_seen[n] for name in BACKBONE)]
        if incomplete:
            missing = sorted(set(BACKBONE) - set(residues_seen[incomplete[0]]))
            raise PdbError(
                f"{source}: {len(incomplete)} of {len(numbers)} residues are missing backbone "
                f"atoms, the first being residue {incomplete[0]} without {missing}. A "
                f"prediction from this backend carries N, CA, C and O on every residue."
            )
        for number in numbers:
            places = list(residues_seen[number].values())
            if len(set(places)) != len(places):
                raise PdbError(
                    f"{source}: residue {number} has two atoms at identical coordinates"
                )

    steps = []
    for first, second in zip(numbers, numbers[1:]):
        if second != first + 1:
            continue
        here, there = residues_seen[first].get("CA"), residues_seen[second].get("CA")
        if here is None or there is None:
            continue
        steps.append(math.dist(here, there))

    if require_backbone:
        if not steps:
            raise PdbError(f"{source}: no consecutively numbered residue pair to measure")
        low, high = CA_STEP_ANGSTROM
        for (first, second), step in zip(
            [(a, b) for a, b in zip(numbers, numbers[1:]) if b == a + 1], steps
        ):
            if not low <= step <= high:
                raise PdbError(
                    f"{source}: alpha carbons of residues {first} and {second} are "
                    f"{step:.4f} angstroms apart, outside {low}-{high}. A bonded pair cannot "
                    f"be this far apart or this close together."
                )

    return {
        "min_ca_step_angstrom": round(min(steps), 4) if steps else "",
        "max_ca_step_angstrom": round(max(steps), 4) if steps else "",
    }


def measure(text, source="<string>", require_backbone=False):
    """Parse a structure and return its measurements without checking which protein it is.

    A truncated file is internally consistent: one chain, contiguous numbering, one alpha
    carbon per residue. Nothing in the file itself reveals that residues are missing. Only a
    comparison against the sequence that was requested detects it, which is why `inspect`
    requires that sequence and this function is named to make its weaker guarantee plain.
    Use it only where no expected sequence exists, such as reconstructing an archived input.
    """
    atoms = parse_atoms(text, source)
    ordered = residues(atoms, source)
    sequence = sequence_of(ordered, source)
    all_atoms, alpha_carbons = plddt_points(atoms, source)
    if len(alpha_carbons) != len(ordered):
        raise PdbError(f"{source}: {len(alpha_carbons)} alpha carbons for {len(ordered)} residues")
    shape = geometry(atoms, source, require_backbone)
    return {
        **shape,
        "sequence": sequence,
        "sequence_sha256": sha256_text(sequence),
        "n_residues": len(ordered),
        "n_atom_records": len(atoms),
        "n_ca_records": len(alpha_carbons),
        "mean_plddt_all_atom_points": sum(all_atoms) / len(all_atoms),
        "mean_plddt_ca_points": sum(alpha_carbons) / len(alpha_carbons),
        "min_plddt_ca_points": min(alpha_carbons),
        "max_plddt_ca_points": max(alpha_carbons),
    }


def inspect(text, expect_sequence, source="<string>"):
    """Parse and fully validate a predicted structure of a known sequence.

    expect_sequence is required rather than optional. Making it optional is what allowed a
    prediction containing a single alpha carbon to be recorded as a finished prediction of a
    36-residue protein: every other check passed, because the file was a consistent
    structure of one residue. The sequence comparison is the only check that detects a
    truncated file or a well-formed prediction of the wrong protein.
    """
    info = measure(text, source, require_backbone=True)
    if info["sequence"] != expect_sequence:
        raise PdbError(
            f"{source}: sequence mismatch, expected {len(expect_sequence)} residues "
            f"({sha256_text(expect_sequence)[:12]}) but found {info['n_residues']} "
            f"({info['sequence_sha256'][:12]})"
        )
    return info


def read_text(path):
    """Read a file, raising PdbError rather than OSError when it cannot be read."""
    try:
        with open(path) as handle:
            return handle.read()
    except OSError as error:
        raise PdbError(f"{path}: cannot be read: {error}") from error


def inspect_file(path, expect_sequence):
    """Read a PDB file and fully validate it against the sequence that was requested."""
    return inspect(read_text(path), expect_sequence, source=str(path))


def measure_file(path):
    """Read a PDB file and measure it without an expected sequence. See `measure`."""
    return measure(read_text(path), source=str(path))

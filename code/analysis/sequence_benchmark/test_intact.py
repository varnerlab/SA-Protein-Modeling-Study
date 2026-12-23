"""Regression tests for interval identity, split leakage, overlap denominators and shuffle scores."""

import io
import unittest
from itertools import combinations

import numpy as np
from Bio import SeqIO

from census import HISTORICAL, read
from intact import DATA, check_fasta, split_check
from intact_reference import information, permute
from intact_score import identity


class IntactTests(unittest.TestCase):
    def test_historical_controls(self):
        # The historical row name alone cannot distinguish a shortened copy from its source.
        rows = read(DATA/"controls.csv")
        stored = {}
        rejected = 0
        for r in rows:
            pf = r["pfam"]
            r["length"] = int(r["length"])
            if pf not in stored:
                path = HISTORICAL.parent/pf/"stored_sequences.fasta"
                with path.open() as stream:
                    stored[pf] = list(SeqIO.parse(stream, "fasta"))
            old = stored[pf][int(r["index"])-1]
            self.assertEqual(old.id, r["name"])
            seq = str(old.seq).upper().translate(str.maketrans("", "", ".-~"))
            candidate = io.StringIO(f">{r['id']}\n{seq}\n")
            if r["archived_input"] == "same_sequence":
                check_fasta(candidate, [r])
            else:
                with self.assertRaises(ValueError):
                    check_fasta(candidate, [r])
                rejected += 1
            if r["name"] == "WEE1_HUMAN/299-569":
                self.assertEqual((len(seq), r["length"]), (243, 271))
        self.assertEqual((len(rows), rejected), (376, 162))

    def test_malformed_records(self):
        rows = read(DATA/"controls.csv")[:2]
        with (DATA/"controls.fasta").open() as stream:
            a, b = list(SeqIO.parse(stream, "fasta"))[:2]
        for r in rows:
            r["length"] = int(r["length"])
        first, second = a.format("fasta"), b.format("fasta")
        check_fasta(io.StringIO(first+second), rows)
        for entry in [first, first+first, second+first, first+second+second, first.replace(a.id, "wrong")+second,
                      f">{a.id}\n{a.seq[::-1]}\n"+second, f">{a.id}\n{a.seq[:-1]}-\n"+second]:
            with self.assertRaises(ValueError):
                check_fasta(io.StringIO(entry), rows)

    def test_cross_split_neighbor(self):
        rows = [dict(fold=j, source=j, sha256=j, component=j, length=5, id=j, pfam="test") for j in range(1, 6)]
        x = np.repeat(np.arange(1, 6, dtype=np.uint8)[:, None], 5, axis=1)
        split_check(x, rows)
        x[1, :4] = x[0, :4]
        with self.assertRaises(ValueError):
            split_check(x, rows)

    def test_overlap(self):
        # In the first pair, three matches and one disagreement share four of five labels per side.
        counts = np.array([[[3, 1]], [[4, 2]]])
        sizes = np.array([5]), np.array([5, 3])
        np.testing.assert_allclose(identity(counts, *sizes, False), [[50, 100/6]])
        np.testing.assert_allclose(identity(counts, *sizes, True), [[75, np.nan]], equal_nan=True)
        with self.assertRaises(ValueError):
            identity(counts, np.array([3]), sizes[1], False)

    def test_associations(self):
        rng = np.random.default_rng(749)
        for n in [4, 20, 80]:
            x = rng.integers(0, 21, (n, 12), dtype=np.uint8)
            x[rng.random(x.shape) < .2] = 0
            shuffled = permute(x, rng)
            np.testing.assert_array_equal(x == 0, shuffled == 0)
            np.testing.assert_array_equal(np.sort(x, axis=0), np.sort(shuffled, axis=0))
            # Independently compute the joint histogram on each pair's complete observations.
            mat = np.zeros((12, 12))
            for i, j in combinations(range(12), 2):
                observed = (x[:, i] > 0) & (x[:, j] > 0)
                hist = np.full((20, 20), .05)
                np.add.at(hist, (x[observed, i]-1, x[observed, j]-1), 1.)
                p = hist/hist.sum()
                ref = np.outer(p.sum(1), p.sum(0))
                mat[i, j] = mat[j, i] = (p*np.log(p/ref)).sum()
            indices = np.triu_indices(12, 1)
            means = mat.sum(1)/11
            corrected = mat-np.outer(means, means)/means.mean()
            raw, apc = information(np.asfortranarray(x))
            np.testing.assert_allclose(raw, mat[indices], atol=1e-12)
            np.testing.assert_allclose(apc, corrected[indices], atol=1e-12)


if __name__ == "__main__":
    unittest.main()

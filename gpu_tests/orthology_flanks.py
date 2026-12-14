"""Test two-sided delta evidence without an external aligner."""
import csv
import itertools
from pathlib import Path
import random
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from genoastra_orthology import flanks, _flank_chain


class FlankTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)

    def delta(self, entries, first=True, query="Q"):
        file = self.folder / (query + ".filter.delta")
        with file.open("w") as f:
            f.write("left.fa right.fa\nNUCMER\n")
            f.write(">r q 500 500\n" if first else ">q r 500 500\n")
            for record in entries:
                if isinstance(record, str):
                    f.write(record + "\n")
                else:
                    x, u, y, v, *gaps = record
                    f.write(f"{x} {u} {y} {v} {len(gaps)} {len(gaps)} 0\n")
                    f.writelines(f"{g}\n" for g in gaps)
                    f.write("0\n")
        return file, first

    def single(self, entries, ref=(101, 120), qry=(201, 220), strand="+",
               first=True, radius=50, minimum=20):
        regions = {"R": ("r", *ref, "+", 100.), "Q": ("q", *qry, strand, 100.)}
        result = flanks([(regions, [])], "R", {"Q": self.delta(entries, first)},
                        self.folder, minimum, radius)
        with (self.folder / "flanks.tsv").open() as f:
            row, = csv.DictReader(f, delimiter="\t")
        self.assertEqual(row["locus"], "locus_0001")
        self.assertEqual(row["supported"], str(int(result[0])))
        return result[0], int(row["left_paired_bp"]), int(row["right_paired_bp"])

    def test_both_file_orders_and_reverse_query(self):
        for first, strand, aln in [
            (True, "+", (81, 152, 181, 252)), (False, "+", (181, 252, 81, 152)),
            (True, "-", (81, 152, 240, 169)), (False, "-", (169, 240, 152, 81))]:
            self.assertEqual(self.single([aln], strand=strand, first=first), (True, 20, 32))

    def test_locus_cannot_support_itself(self):
        alns = [(101, 120, 201, 220), (81, 100, 181, 200), (121, 139, 221, 239)]
        self.assertEqual(self.single(alns[:1]), (False, 0, 0))
        self.assertEqual(self.single(alns), (False, 20, 19))
        self.assertEqual(self.single(alns + [(140, 140, 240, 240)]), (True, 20, 20))

    def test_bounds_orientation_and_wrong_contig(self):
        hits = [(1, 220, 101, 320), (121, 170, 275, 324)]
        self.assertEqual(self.single(hits), (True, 50, 50))
        self.assertEqual(self.single([(51, 100, 111, 160), (121, 170, 291, 242),
                                     ">r q2 500 500", (1, 220, 101, 320)]), (False, 10, 0))
        self.assertEqual(self.single([(1, 220, 91, 310)]), (True, 40, 40))

    def test_disjoint_monotone_chain(self):
        # Duplicate, overlapping and crossing segments cannot double count.
        a = (61, 75, 171, 185)
        b = (81, 95, 151, 165)
        c = (70, 84, 183, 197)
        right = (121, 149, 221, 249)
        self.assertEqual(self.single([a, b, c, a, right]), (False, 15, 29))
        self.assertEqual(self.single([b, c, a, (96, 100, 196, 200), right]), (True, 20, 29))

    def test_random_indels_against_paired_column_oracle(self):
        rng = random.Random(37)
        for rev, first in itertools.product((False, True), repeat=2):
            for _ in range(20):
                moves = ["P"] + rng.choices("PXY", [7, 1, 1], k=190) + ["P"]
                x0, y0, sign = 1, 400 if rev else 1, -1 if rev else 1
                x, y, run = x0, y0, 0
                pairs, deltas = [], []
                for move in moves:
                    if move == "P":
                        pairs.append((x, y) if first else (y, x))
                        run += 1
                    else:
                        deltas.append((run + 1) * (1 if move == "X" else -1))
                        run = 0
                    x += move != "Y"
                    y += sign * (move != "X")
                pairs.sort()
                left = rng.randrange(10, len(pairs) - 25)
                r1, q1 = pairs[left]
                r2, q2 = pairs[left + 15]
                expected_left = sum(0 < r1-r <= 45 and 0 < sign*(q1-q) <= 45 for r, q in pairs)
                expected_right = sum(0 < r-r2 <= 45 and 0 < sign*(q-q2) <= 45 for r, q in pairs)
                actual = self.single([(x0, x-1, y0, y-sign, *deltas)], (r1, r2), sorted((q1, q2)),
                                     "-" if rev else "+", first, 45, 20)
                self.assertEqual(actual, (min(expected_left, expected_right) >= 20,
                                          expected_left, expected_right))

    def test_chain_against_exhaustive_subsets(self):
        rng = random.Random(171)
        for _ in range(100):
            pieces = []
            for _ in range(7):
                x, y, n = rng.randrange(25), rng.randrange(25), rng.randrange(1, 9)
                pieces.append((x, x+n-1, y, y+n-1, n))
            expected = max(sum(p[-1] for p in group)
                           for k in range(1, len(pieces)+1)
                           for group in itertools.combinations(sorted(pieces), k)
                           if all(a[1] < b[0] and a[3] < b[2] for a, b in zip(group, group[1:])))
            self.assertEqual(_flank_chain(pieces), expected)

    def test_bad_delta_and_parameters(self):
        with self.assertRaises(ValueError):
            self.single([(1, 220, 101, 321)])
        with self.assertRaises(ValueError):
            self.single(["1 40 1 40 0 0 0"])
        with self.assertRaises(ValueError):
            self.single([], minimum=51)

    def test_all_species_required(self):
        loci = [({"R": ("r", i, i+19, "+", 100.), "Q": ("q", i, i+19, "+", 100.),
                  "Z": ("q", i, i+19, "+", 100.)}, []) for i in (50, 150, 250)]
        files = {"Q": self.delta([(1, 200, 1, 200)]),
                 "Z": self.delta([(100, 300, 100, 300)], False, "Z")}
        self.assertEqual(flanks(loci, "R", files, self.folder, 20, 50), [False, True, False])


if __name__ == "__main__":
    unittest.main()

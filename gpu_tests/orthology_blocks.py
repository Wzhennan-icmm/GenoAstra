"""Regression tests for the synteny check. No aligner or BLAST is needed."""
import csv
from pathlib import Path
import random
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import genoastra_orthology as o


def candidate(a=10, b=20, c=100, d=110, strand="-", target="scaf"):
    return ({"R": ("chrX", a, b, "+", 100), "S": (target, c, d, strand, 97)}, [])


BLOCK = ("chrX", 10, 20, "scaf", 100, 110, "-", 1, 11, 97.0)


class BlockContext(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)

    def pair(self, rows, query="S", swap=False):
        a, b = (query, "R") if swap else ("R", query)
        path = self.out / (a + "__" + b + ".blocks.tsv")
        with path.open("w", newline="") as f:
            f.write(f"#{a}_seq\tstart\tend\t{b}_seq\tstart\tend\tstrand\talignments\taligned_bp\tidentity\n")
            for row in rows:
                if swap:
                    row = row[3:6] + row[:3] + row[6:]
                f.write("\t".join(map(str, row)) + "\n")
        return path, not swap

    def records(self):
        with (self.out / "block_context.tsv").open() as f:
            return list(csv.DictReader(f, delimiter="\t"))

    def test_boundaries_orientation_and_contigs(self):
        cases = [candidate(), candidate(9), candidate(b=21), candidate(c=99),
                 candidate(d=111), candidate(strand="+"), candidate(target="chrX")]
        for swap in (False, True):
            flags = o.context(cases, "R", {"S": self.pair([BLOCK], swap=swap)}, self.out)
            self.assertEqual(flags, [True] + [False] * 6)
            self.assertTrue(all(type(flag) is bool for flag in flags))
            self.assertEqual([r["reason"] for r in self.records()],
                             ["covered", "reference_outside_block", "reference_outside_block",
                              "query_outside_block", "query_outside_block", "strand_mismatch",
                              "no_contig_pair"])

    def test_one_block_must_contain_both_spans(self):
        rows = [("chrX", 10, 20, "scaf", 101, 120, "-", 1, 11, 97.0),
                ("chrX", 11, 25, "scaf", 100, 110, "-", 1, 15, 98.0)]
        self.assertEqual(o.context([candidate()], "R", {"S": self.pair(rows)}, self.out), [False])
        self.assertEqual(self.records()[0]["covering_blocks"], "0")

    def test_all_species_and_multiple_hits(self):
        item = candidate()
        item[0]["T"] = ("T1", 1, 11, "+", 92)
        rows = [BLOCK, ("chrX", 5, 40, "scaf", 95, 125, "-", 2, 30, 99)]
        pairs = {"S": self.pair(rows), "T": self.pair([], "T", swap=True)}
        self.assertEqual(o.context([item], "R", pairs, self.out), [False])
        s, t = self.records()
        self.assertEqual((s["locus"], s["covering_blocks"], s["max_aligned_bp"]), ("locus_0001", "2", "30"))
        self.assertEqual((t["supported"], t["max_aligned_bp"]), ("0", "0"))
        pairs["T"] = self.pair([("chrX", 1, 21, "T1", 1, 15, "+", 1, 21, 92)], "T", swap=True)
        self.assertEqual(o.context([item], "R", pairs, self.out), [True])

    def test_invalid_block_or_missing_species(self):
        for field, value in [(0, ""), (1, 0), (2, 9), (4, "bad"), (5, 98),
                             (6, "?"), (7, 0), (8, 0), (9, "nan"), (9, 101)]:
            bad = list(BLOCK)
            bad[field] = value
            with self.subTest(field=field, value=value), self.assertRaises(ValueError):
                o.context([candidate()], "R", {"S": self.pair([BLOCK, bad])}, self.out)
        path, _ = self.pair([BLOCK])
        for files in [{}, {"S": (path, False)}, {"U": (path, True)}, {"S": self.pair([BLOCK[:-1]])}]:
            with self.assertRaises(ValueError):
                o.context([candidate()], "R", files, self.out)
        path.write_text("")
        with self.assertRaises(ValueError):
            o.context([candidate()], "R", {"S": (path, True)}, self.out)

    def test_against_brute_force(self):
        rng = random.Random(29)
        def intervals():
            x, y = rng.randint(1, 500), rng.randint(1, 500)
            return x, y, rng.choice(("+", "-"))
        rows = [("chrX", x, x + 50, "scaf", y, y + 50, z, 1, 51, 97)
                for x, y, z in (intervals() for _ in range(300))]
        cases = [candidate(x, x + 10, y, y + 10, z) for x, y, z in (intervals() for _ in range(200))]
        expected = []
        for regions, _ in cases:
            _, a, b, _, _ = regions["R"]
            _, c, d, strand, _ = regions["S"]
            expected.append(sum(x <= a and b <= y and u <= c and d <= v and z == strand
                                for _, x, y, _, u, v, z, *_ in rows))
        self.assertGreater(max(expected), 1)
        for swap in (False, True):
            answers = o.context(cases, "R", {"S": self.pair(rows, swap=swap)}, self.out)
            self.assertEqual(answers, list(map(bool, expected)))
            self.assertEqual([int(r["covering_blocks"]) for r in self.records()], expected)


if __name__ == "__main__":
    unittest.main()

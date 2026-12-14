"""Local checks for locus scoring and serial versus per-target output.

The integration fixture stubs BLASTN execution. Run the actual species
screen separately on Linux with NCBI BLAST+ installed.
"""
import argparse
import io
import json
from itertools import combinations
from pathlib import Path
from random import Random
import subprocess
import tempfile
import unittest
from unittest.mock import patch
import audit as s


def h(qa, qb, sa, sb, ident=95):
    return s.HSP(qa, qb, sa, sb, ident, 100)


def evaluate(*other):
    return s.assess([("1", h(1, 1000, 101, 1100)), *other], 1000, s.Region("1", 101, 1100, "+"))


class TestScores(unittest.TestCase):
    def test_unique(self):
        r = evaluate()
        self.assertEqual((r["expected"], r["other_single"], r["other_chain_only"]), (1, 0, 0))

    def test_full(self):
        r = evaluate(("2", h(1, 800, -900, -101, 80)), ("X_un", h(1, 950, 1, 950)))
        self.assertEqual((r["other_primary"], r["other_unplaced"]), (1, 1))
        self.assertEqual((r["other_single"], r["other_chain_only"]), (1, 0))

    def test_low_identity_or_short(self):
        r = evaluate(("2", h(1, 1000, 1, 1000, 79.999)), ("X", h(1, 799, 1, 799)))
        self.assertEqual((r["other_primary"], r["other_unplaced"]), (0, 0))

    def test_reverse(self):
        r = s.assess([("1", h(1, 500, -1100, -601)), ("1", h(501, 1000, -600, -101))],
                     1000, s.Region("1", 101, 1100, "-"))
        self.assertEqual((r["expected"], r["expected_hsps"], r["expected_target_bp"]), (1, 2, 1000))
        r = evaluate(("2", h(1, 500, -1100, -601)), ("2", h(501, 1000, -600, -101)))
        self.assertEqual((r["other_location"], r["other_hsps"], r["other_chain_only"]),
                         ("2:101-1100(-)", 2, 1))

    def test_expected(self):
        for match, ok in [
            (h(1, 800, 201, 1000, 70), 1),
            (h(1, 800, 201, 999), 0),
            (h(1, 1000, -1100, -101), 0),
            (h(1, 799, 201, 1000), 0),
        ]:
            r = s.assess([("1", match)], 1000, s.Region("1", 101, 1100, "+"))
            self.assertEqual(r["expected"], ok)
            self.assertEqual(r["other_single"], 0)

    def test_no_double_count(self):
        r = evaluate(("1", h(1, 400, 1101, 1500)), ("1", h(401, 800, 1501, 1900)))
        self.assertEqual((r["other_qbp"], r["other_chain_only"]), (800, 1))
        for other in [
            ("1", h(390, 799, 1490, 1899)),  # q union 799
            ("1", h(1, 500, 1501, 2000)),   # same query segment
            ("1", h(401, 800, 1702, 2101)), # large gap
            ("1", h(401, 800, 1652, 2051)), # diagonal mismatch
            ("2", h(401, 800, 1501, 1900)), # different chromosome
            ("1", h(401, 800, -1900, -1501)),
        ]:
            r = evaluate(("1", h(1, 400, 1101, 1500)), other)
            self.assertEqual(r["other_chain_only"], 0)

    def test_threshold_join(self):
        r = evaluate(("2", h(1, 450, 201, 650)), ("2", h(401, 800, 601, 1000)))
        self.assertEqual((r["other_qbp"], r["other_chain_only"]), (800, 1))
        r = evaluate(("2", h(1, 450, 201, 650)), ("2", h(400, 800, 600, 1000)))
        self.assertEqual(r["other_chain_only"], 0)

    def test_random_chains_against_exhaustive_search(self):
        def exhaustive(parts, expected):
            for size in range(1, len(parts)+1):
                for run in combinations(sorted(parts, key=lambda p: p.a), size):
                    if any(not (i.a < j.a and i.b < j.b and i.x < j.x and i.y < j.y)
                           or not (-5 <= j.a-i.b-1 <= 20 and -5 <= j.x-i.y-1 <= 20)
                           or abs((j.a-i.b)-(j.x-i.y)) > 15 for i, j in zip(run, run[1:])):
                        continue
                    if len(set().union(*(range(p.a, p.b+1) for p in run))) < 80:
                        continue
                    if expected:
                        target = set(range(expected[0], expected[1]+1))
                        union = set().union(*(range(p.x, p.y+1) for p in run))
                        if len(target & union) < 80:
                            continue
                    return True
            return False

        rng = Random(18)
        for _ in range(5000):
            parts = []
            for _ in range(rng.randint(1, 9)):
                a = rng.randint(1, 81)
                b = rng.randint(a+19, 100)
                x, y = a+rng.randint(-12, 12), b+rng.randint(-6, 6)
                parts.append(h(a, b, x, y))
            for expected in (None, (1, 100)):
                self.assertEqual(bool(list(s.qualifying_paths(parts, 100, expected))),
                                 exhaustive(parts, expected))


class MockDB:
    def __init__(self, cmd, **kwargs):
        self.stdin = io.BytesIO()
        MockDB.target = cmd[cmd.index("-title")+1]

    def wait(self):
        return 0

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def mock_blast(cmd, **kwargs):
    fa = Path(cmd[cmd.index("-query")+1])
    out = Path(cmd[cmd.index("-out")+1])
    keys = list(s.fasta(fa))
    with out.open("w") as dest:
        for name, seq in keys:
            if MockDB.target == "Osat":
                print(name, "ctg_1", 100, 1, 100, 1, 100, 100, 100, 0, file=dest)
            else:
                print(name, "ctg_1", 100, 1, 100, 100, 1, 100, 100, 0, file=dest)
                if name == "q1":
                    print(name, "ctg_2", 100, 1, 50, 1, 50, 90, 10, 0, file=dest)
                    print(name, "ctg_2", 100, 51, 100, 51, 100, 90, 10, 0, file=dest)
                if name == "q3":
                    print(name, "ctg_3", 100, 1, 100, 1, 100, 95, 10, 0, file=dest)


class Integration(unittest.TestCase):
    @patch.object(subprocess, "Popen", MockDB)
    @patch.object(subprocess, "run", mock_blast)
    @patch.object(subprocess, "check_output", lambda *a, **kw: "test-version")
    def test_merge(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as d:
            base = Path(d)
            args = argparse.Namespace(phylo=base/"phylo", input=base/"input", ref="Osat",
                                      screen=base/"screen", threads=4)
            (args.phylo/"loci").mkdir(parents=True)
            args.screen.mkdir()
            args.input.mkdir()
            source = "ACGTG"*20
            rev = source.encode().translate(s.RC)[::-1].decode()
            (args.input/"Osat.fa").write_text(">1\n" + source + "\n")
            (args.input/"Lper.fa").write_text(">1\n" + rev + "\n>2\n" + rev + "\n>aux\n" + rev + "\n")
            with (args.phylo/"loci.tsv").open("w") as t:
                print("locus\tspecies\tsequence\tstart\tend\tstrand\tlength", file=t)
                for i in range(3):
                    lid = "locus_%04d" % i
                    print(lid, "Osat", "1", 1, 100, "+", 100, file=t, sep="\t")
                    print(lid, "Lper", "1", 1, 100, "-", 100, file=t, sep="\t")
                    (args.phylo/"loci"/(lid+".fa")).write_text(">Osat\n"+source+"\n>Lper\n"+source+"\n")
            sample = s.read_sample(args.phylo, args.ref)
            for target in sample[1]:
                s.run_target(args, sample, target)
            s.merge(args, sample)
            report = json.loads((args.screen/"summary.json").read_text())
            self.assertEqual(report["locus_counts"], dict(competing=2, supported=1, unsupported=0))
            self.assertEqual(report["loci_flagged_only_by_chains"], 1)
            self.assertEqual((args.screen/"supported.txt").read_text(), "locus_0002\n")
            (args.screen/"Lper.searches.tsv").write_text("bad")
            with self.assertRaises(ValueError):
                s.merge(args, sample)
            (args.input/"Lper.fa").write_text(">1\n" + source + "\n")
            with self.assertRaisesRegex(ValueError, "disagrees"):
                s.run_target(args, sample, "Lper")


if __name__ == "__main__":
    unittest.main()

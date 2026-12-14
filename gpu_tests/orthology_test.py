#!/usr/bin/env python3
"""Unit and regression tests for the pre-MSA orthology screen (no BLAST installation needed)."""
import argparse
import csv
import gzip
import io
import json
from itertools import combinations
from pathlib import Path
from random import Random
import sys
import tempfile
import unittest
from unittest.mock import patch
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import genoastra_orthology as s
import mumsyn as m


def h(qa, qb, sa, sb, ident=95):
    return s.HSP(qa, qb, sa, sb, ident, 100)


def evaluate(*other):
    return s.assess([("1", h(1, 1000, 101, 1100)), *other], 1000, s.Region("1", 101, 1100, "+"), {"1","2"})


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


    def test_tandem_extension_and_custom_thresholds(self):
        self.assertEqual(evaluate(("1",h(1,1000,1098,2097)))["other_qbp"],1000)
        self.assertEqual(evaluate(("1",h(1,1000,105,1104)))["other_qbp"],0)
        matches = [("2",h(1,825,1,825,87))]
        place = s.Region("1",101,1100,"+")
        self.assertEqual(s.assess(matches,1000,place,coverage=83)["other_qbp"],0)
        self.assertEqual(s.assess(matches,1000,place,identity=88)["other_qbp"],0)
        self.assertEqual(s.assess(matches,1000,place,identity=87)["other_qbp"],825)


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


class Integration(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = Path(tmp.name)
        self.base = self.d / "input.fa"
        self.base.write_text(">contig1\nAAAA\n>other\nTTTT\n")
        self.full = self.d / "full.fa.gz"
        self.sites = [({"A":("contig1",1,4,"+",100), "B":("contig1",1,4,"+",100)},
                       [("A","AAAA"),("B","AAAA")])]
        parser = argparse.ArgumentParser()
        m.add_tree_args(parser)
        self.args = parser.parse_args(["--loci","1","--orthology","reciprocal"])
        self.args.threads = 1

    def test_superset_verifies_even_unsampled_records(self):
        key = ("locus_0001", "A")
        def build(text):
            with gzip.open(self.full,"wt") as f:
                f.write(text)
            with patch.object(s.subprocess, "Popen", MockDB):
                return s.build_db(self.full, "A", {key:s.Region("contig1",1,4,"+")},
                                  {key:b"AAAA"}, self.d/"db", self.base)
        self.assertEqual(build(">aux\nAGTC\n>other\ntt\ntt\n>contig1\naaaa\n")[1:],(12,{"contig1","other"}))
        for text in (">contig1\nAAAA\n", ">contig1\nAAAA\n>other\nTTTA\n",
                     ">contig1\nAAAA\n>other\nTTTT\n>other\nTTTT\n"):
            with self.assertRaises(ValueError):
                build(text)

    def test_controls_and_missing_tool(self):
        with patch.object(s.shutil,"which",return_value=None):
            with self.assertRaisesRegex(ValueError,"BLAST"):
                s.validate_options(self.args)
        with patch.object(s.shutil,"which",return_value="tool"):
            for name,v in [("copy_identity",float("nan")),("orthology_coverage",101),
                           ("orthology_min_loci",2),("flank_bp",3),
                           ("orthology_fasta",["X="+str(self.base)]),
                           ("orthology_fasta",["A="+str(self.base)]*2)]:
                bad=argparse.Namespace(**vars(self.args))
                setattr(bad,name,v)
                with self.assertRaises(ValueError):
                    s.validate_options(bad, ["A","B"])

    def test_reason_precedence_no_rescue(self):
        def stub(candidates, paths, ref, outdir, **kwargs):
            (outdir/"screen.json").write_text("{}")
            return ["competing","unsupported","supported","supported","supported"]
        self.args.orthology="flanked"
        with patch.object(s,"screen",stub), patch.object(s,"context",return_value=[True,True,False,True,True]), \
                patch.object(s,"flanks",return_value=[True,False,False,False,True]):
            def select():
                return s.select(self.sites*5,"A",{},self.args,self.d,{},{},{},{})
            self.assertEqual(select(),[4])
            with (self.d/"decisions.tsv").open() as f:
                rows=list(csv.DictReader(f,delimiter="\t"))
            self.assertEqual([r["reason"] for r in rows],["competing","unsupported","no_block","weak_flanks","kept"])
            self.args.orthology_min_loci=2
            with self.assertRaisesRegex(ValueError,"below minimum"):
                select()

    def test_empty_searches_are_unsupported(self):
        def empty(cmd,cwd,check):
            (Path(cwd)/"hits.tsv").write_text("")
        with patch.object(s,"build_db",return_value=({"ctg_1":"contig1"},4,{"contig1"})), \
                patch.object(s.subprocess,"run",empty), patch.object(s.subprocess,"check_output",return_value="blastn"):
            self.assertEqual(s.screen(self.sites,{"A":self.base,"B":self.base},"A",self.d),["unsupported"])
        with (self.d/"searches.tsv").open() as f:
            rows=list(csv.DictReader(f,delimiter="\t"))
        self.assertEqual(len(rows),4)
        self.assertTrue(all(r["expected"]=="0" for r in rows))


if __name__ == "__main__":
    unittest.main()

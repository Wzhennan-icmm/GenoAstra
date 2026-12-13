#!/usr/bin/env python3
"""BPP chain parser and single-chain regression checks. Run from any directory."""
import argparse
import contextlib
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import mumsyn as m


class ChainChecks(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.path = self.root / "out.mcmc.txt"
        tree = m.parse_newick("((hg38,panTro6),S12);")
        self.clades = [m.tree_leaves(n) for n in m.tree_nodes(tree)]
        self.back = {"hg38": "hg38", "panTro6": "panTro6", "S12": "12"}
        self.new = "Gen theta:4:hg38,panTro6,S12 tau:4:hg38,panTro6,S12 tau:5:hg38,panTro6 lnL"
        self.old = "Gen theta_4hg38panTro6S12 tau_4hg38panTro6S12 tau_5panTro6hg38 lnL"
        self.rows = "2 .005 .010 .002 -40\n4 .009 .012 .005 -45\n"

    def parse(self, header, rows=None, expected=None):
        self.path.write_text(header + "\n" + (self.rows if rows is None else rows))
        return m.bpp_a00_samples(self.path, self.clades, self.back, 2, expected)

    def test_schemas(self):
        first = self.parse(self.new)
        second = self.parse(self.old, expected=set(first))
        self.assertEqual(first, second)
        self.assertEqual(first[("tau", frozenset(self.back.values()))], [.010, .012])
        self.assertEqual(first[("tau", frozenset(["panTro6", "hg38"]))], [.002, .005])
        self.assertEqual(m.ess([.01] * 500), 0)

    def test_bad_clades(self):
        for h in ["tau:5:hg38,hg38", "tau:4:panTro6,X", "theta_4unknown", "tau:3:"]:
            with self.subTest(h=h), contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                self.parse(self.new.replace("tau:5:hg38,panTro6", h))
        tips = [["AB", "C"], ["A", "BC"]]
        back = {n: n for c in tips for n in c}
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            m.bpp_parameter_key("tau_7ABC", tips, back)
        self.assertEqual(m.bpp_parameter_key("tau:7:A,BC", tips, back), ("tau", frozenset(["A", "BC"])))

    def test_number_only_nodes(self):
        # Small version of the unlabeled trace emitted above ten species.
        # Tip order is different from the guide. Node 5 is the root here.
        marker = "Map of populations and ancestors (1 in map indicates ancestor):\n"
        table = (marker + "   Species  1 2 3 4 5\n"
                 "1 panTro6 1 0 0 1 1\n2 S12 0 1 0 0 1\n3 hg38 0 0 1 1 1\n"
                 "4 panTro6hg38 0 0 0 1 1\n5 panTro6hg38S12 0 0 0 0 1\n")
        log = self.root / "bpp.log"
        log.write_text(table)
        labeled = self.parse(self.new)
        for sep in (":", "_"):
            header = "Gen theta{0}5 tau{0}5 tau{0}4 lnL".format(sep)
            self.assertEqual(self.parse(header, expected=set(labeled)), labeled)
        with contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit):
                self.parse(header.replace("tau_4", "tau_6"))
            for bad in ["", table[:-4], table.replace("1 panTro6", "1 S12"),
                        table.replace("1 0 0 1 1", "1 0 0 0 1"),
                        table.replace("0 0 0 1 1", "0 0 0 1 0"),
                        table + "# bpp --cfile bpp.ctl (control file dialect of BPP 4.8)\n"]:
                log.write_text(bad)
                with self.subTest(bad=bad), self.assertRaises(SystemExit):
                    self.parse(header)

    def test_chain_integrity(self):
        for rows in ["", self.rows.splitlines()[0], self.rows + "5 .005\n",
                     self.rows.replace(".010", "bad"), self.rows.replace(".010", "nan")]:
            with self.subTest(rows=rows), contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                self.parse(self.new, rows)
        keys = set(self.parse(self.old))
        for h in [self.new.replace("tau:5:hg38,panTro6", "lnRate"),
                  self.new.replace("tau:5:hg38,panTro6", "tau:4:hg38,panTro6,S12"),
                  self.new.replace("theta:4:hg38,panTro6,S12", "lnRate")]:
            with self.subTest(h=h), contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                self.parse(h, expected=keys)

    def test_single_chain(self):
        p = argparse.ArgumentParser()
        m.add_tree_args(p)
        args = p.parse_args(["--bpp-runs", "1", "--bpp-nsample", "500"])
        args.out = str(self.root)
        names = list(self.back.values())
        (self.root / "l.aln.fa").write_text(">hg38\nACTG\n>panTro6\nACAG\n>12\nGCCA\n")

        def fake_job(exe, directory, make_ctl, dialects):
            d = Path(directory)
            d.mkdir()
            (d / "out.txt").write_text("(A) Best trees in the sample\n500 1 1 ((hg38,panTro6),S12);\n")
            (d / "out.mcmc.txt").write_text(self.new + "\n" + self.rows * 250)
            return dialects[0]

        with patch.object(m, "bpp_job", fake_job), patch.object(m, "bpp_version", return_value=((4, 8, 8), "test")):
            info = m.run_bpp(args, "fixture", ["l"], str(self.root), names, str(self.root), 1, None)
        self.assertFalse(info["A01"]["converged"])
        self.assertFalse(info["A00"]["converged"])
        self.assertTrue((self.root / "bpp" / "A00_parameters.tsv").is_file())


if __name__ == "__main__":
    unittest.main()

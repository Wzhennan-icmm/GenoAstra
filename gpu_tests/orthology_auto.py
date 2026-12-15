"""Deterministic tests for auto classification and replay. No external tools."""
import argparse
import csv
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import genoastra_orthology as o
import mumsyn as m


def rows(file):
    with file.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


class Audit(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        root = self.root = Path(scratch.name)
        (root / "pairs").mkdir()
        self.delta = root / "pairs" / "R__S.filter.delta"
        self.delta.write_text("r.fa s.fa\nNUCMER\n>r s 120000 120000\n"
                              "1 30000 1 30000 0 0 0\n0\n"
                              "40001 41000 77001 78000 0 0 0\n0\n"
                              "90001 120000 90001 120000 0 0 0\n0\n")
        genomes = []
        for name in ["R", "S"]:
            path = root / (name + ".fa")
            path.write_text(">" + name.lower() + "\n" + "ACGT"*30000 + "\n")
            genomes.append(dict(name=name, seqs=[[name.lower(), 120000]], path=str(path),
                                file=m.file_record(str(path))))
        (root / "mumsyn.json").write_text(json.dumps(dict(genomes=genomes, pairs=[["R", "S"]])))
        self.table = root / "input.tsv"
        self.lines = ["locus\tspecies\tsequence\tstart\tend\tstrand\tlength"]
        for lid, r, s in [(7, 10000, 10000), (19, 40001, 77001), (57, 1000, 1000)]:
            for name, start in (("R", r), ("S", s)):
                self.lines.append("locus_%04d\t%s\t%s\t%d\t%d\t+\t1000" %
                                  (lid, name, name.lower(), start, start+999))
        self.table.write_text("\n".join(self.lines)+"\n")

    def args(self, mode="auto"):
        parser = argparse.ArgumentParser()
        m.add_tree_args(parser, audit=True)
        m.add_block_args(parser)
        args = parser.parse_args(["--orthology", mode, "--block-gap", "250000", "--min-block", "100000"])
        args.cmd, args.threads = "orthology", 1
        args.out, args.candidates, args.output_dir = str(self.root), str(self.table), str(self.root/mode)
        return args

    def audit(self, mode="auto", duplicate=False):
        def synthetic(target, path, aligned, spans, dna, queries, outdir, threads, coverage, identity, auto):
            result = []
            for lid, src in queries:
                site = spans[lid, target]
                matches = [(site.chrom, o.HSP(1, 1000, site.lo, site.hi, 97, 100))]
                if duplicate and lid == "locus_0007" and src == target == "S":
                    matches.append(("scaffold", o.HSP(1, 1000, 1, 1000, 92, 99)))
                score = o.assess(matches, 1000, site, {site.chrom}, coverage, identity, auto)
                result.append(dict(locus=lid, source=src, target=target, **score))
            return result, {}

        with patch.object(m, "_orthology_module", return_value=o), \
                patch.object(o.shutil, "which", return_value="available"), \
                patch.object(o, "_search", synthetic), \
                patch.object(o.subprocess, "check_output", return_value="blastn"):
            m.do_orthology(self.args(mode))
        return self.root/mode

    def test_envelope_and_999_bp(self):
        old = rows(self.audit("flanked")/"decisions.tsv")
        self.assertEqual([r["reason"] for r in old], ["kept", "kept", "weak_flanks"])
        folder = self.audit()
        calls = rows(folder/"calls.tsv")
        self.assertEqual([r["status"] for r in calls], ["putative_1to1", "review", "review"])
        self.assertEqual([r["reason"] for r in rows(folder/"decisions.tsv")],
                         ["kept", "outside_chain", "weak_flanks"])
        self.assertEqual((calls[1]["block"], calls[1]["member_block"]), ("covered", "0"))
        self.assertEqual((calls[2]["left_paired_bp"], calls[2]["required_bp"]), ("999", "1000"))
        self.assertEqual([p.name for p in (folder/"loci").glob("*.fa")], ["locus_0007.fa"])
        self.assertEqual(json.loads((folder/"summary.json").read_text())["searches"], 12)
        self.assertFalse((self.root/"phylo").exists())
        with self.assertRaises(SystemExit):
            self.audit()

    def test_self_only_copy(self):
        folder = self.audit(duplicate=True)
        call = rows(folder/"calls.tsv")[0]
        self.assertEqual((call["competing_extra"], call["status"]), ("query_self", "ambiguous_copy"))
        self.assertEqual(rows(folder/"loci.tsv"), [])

    def test_rerun_rejects_inconsistent_inputs(self):
        for lines in (self.lines[:-1], self.lines+[self.lines[-1]],
                      [r.replace("locus_0007", "../escape") for r in self.lines],
                      [r.replace("77001\t78000", "77002\t78001") for r in self.lines],
                      self.lines+[r.replace("0007", "0099") for r in self.lines[1:3]]):
            self.table.write_text("\n".join(lines)+"\n")
            with self.assertRaises(SystemExit):
                self.audit()
            self.assertFalse((self.root/"auto").exists())
        self.table.write_text("\n".join(self.lines)+"\n")
        (self.root/"R.fa").write_text(">r\n"+"TCGT"*30000+"\n")
        with self.assertRaises(SystemExit):
            self.audit()

    def test_reversed_delta_file_and_reverse_strand(self):
        self.delta.write_text("s.fa r.fa\nNUCMER\n>s r 120000 120000\n1 120000 120000 1 0 0 0\n0\n")
        idx = m.CoverIndex(m.parse_delta_full(str(self.delta), strict=True), False)
        window = {"R": ("r", 40001, 41000, "+", 100), "S": idx.map("r", 40001, 41000, True)}
        self.assertEqual(window["S"][:4], ("s", 79001, 80000, "-"))
        chain = m.build_blocks(m.parse_delta(str(self.delta)), 250000, 100000)
        self.assertEqual(o.chain_support([(window, [])], "R", "S", chain, False), [1])


if __name__ == "__main__":
    unittest.main()

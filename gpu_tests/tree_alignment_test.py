"""MAFFT alignment integrity and GUI routing without external programs."""
import argparse
import contextlib
import io
from pathlib import Path
import runpy
import sys
import tempfile
from types import SimpleNamespace
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import mumsyn as m


class AlignmentChecks(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.d = Path(tmp.name)

    def test_case(self):
        st = m.alignment_stats([('A','aact'),('B','aaca'),('C','gcct'),('D','gcca')])
        self.assertEqual((st['variable'], st['parsimony_informative'], st['complete']), (3, 3, 4))
        self.assertEqual(m.alignment_stats([('A', 'A-C'), ('B', 'AtN')])['complete'], 1)

    def test_bad_alignments(self):
        src, dst = self.d / 'a.fa', self.d / 'a.aln.fa'
        m.write_fasta(src, [('A','ACC'),('B','ATG'),('C','TTG')])
        good = [('B','a-tg'),('A','acc-'),('C','ttg-')]
        m.write_fasta(dst, good)
        self.assertEqual(m.checked_alignment(src, dst)[0], ('B', 'A-TG'))
        for bad in [good[:2],good+[good[0]],good[:2]+[('C','ttg')],good[:2]+[('C','----')],
                    good[:2]+[('D','TTG-')],good[:2]+[('C','AAC-')]]:
            m.write_fasta(dst, bad)
            with self.subTest(bad=bad), contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                m.checked_alignment(src, dst)

    def test_bad_partition(self):
        parser = argparse.ArgumentParser()
        m.add_tree_args(parser)
        errors = io.StringIO()
        args = parser.parse_args(['--tree-msa','concat','--tree-partition'])
        with contextlib.redirect_stderr(errors), self.assertRaises(SystemExit):
            m.tree_tools(args, list("ABC"), ["concat"])
        self.assertIn('--tree-partition requires', errors.getvalue())

    def test_gui(self):
        gui = runpy.run_path(str(ROOT / 'scripts/mumsyn-gui.py'))
        env = SimpleNamespace(cpus=1, cuda=False, engines=['minimap2'],
                              tools={x:x for x in ['nucmer','delta-filter','mumsyn','mafft','iqtree']},
                              workdir=str(self.d))
        gs = []
        for s in "ABC":
            p = self.d / (s+'.fa')
            p.write_text('>seq\n'+'ACGT'*200+'\n')
            gs.append(dict(path=str(p)))
        opt = dict(genomes=gs, loci=1, aligners=['minimap2'], strict_loci=True, locus_min_gap=3000)
        steps = gui['build_multi'](opt, env)['steps']
        cmd = next(step['argv'] for step in steps if '--loci' in step['argv'])
        self.assertIn('--strict-loci',cmd)
        self.assertEqual(cmd[cmd.index('--locus-min-gap')+1],'3000')


if __name__ == '__main__':
    unittest.main()

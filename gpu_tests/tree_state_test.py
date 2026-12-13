#!/usr/bin/env python3
"""Regression tests for input validation, failed reruns, rollback and stale reports."""
import argparse
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import mumsyn as m


class TreeState(unittest.TestCase):
    def setUp(self):
        t = tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.out = Path(t.name)
        self.phylo = self.out / 'phylo'
        self.phylo.mkdir()
        self.old = self.phylo / 'loci.tsv'
        self.old.write_text('old\n')
        self.tree = self.phylo / 'tree.json'
        self.tree.write_text('{"old": true}\n')
        (self.out / 'pairs').mkdir()
        self.genomes = []
        for g in 'ABC':
            p = self.out / (g + '.fa')
            p.write_text('>chr1\n' + 'ACGT' * 25 + '\n')
            self.genomes.append(dict(name=g, path=str(p), seqs=[['chr1', 100]],
                                     lens={'chr1': 100}, file=m.file_record(str(p))))
        self.state = dict(method='minimap2', genomes=self.genomes,
                          pairs=[['A', 'B'], ['C', 'A']], run={'filter': '1'})
        for a, b in self.state['pairs']:
            self.delta = self.out / 'pairs' / (a + '__' + b + '.filter.delta')
            self.delta.write_text(a + '.fa ' + b + '.fa\nNUCMER\n>chr1 chr1 100 100\n1 100 1 100 0 0 0\n0\n')
        (self.out / 'mumsyn.json').write_text(json.dumps(self.state))
        parser = argparse.ArgumentParser()
        m.add_tree_args(parser)
        self.args = parser.parse_args(['--loci', '1', '--locus-len', '100'])
        self.args.out, self.args.threads = str(self.out), 1

    def build(self, args, state, stage):
        (Path(stage) / 'loci.tsv').write_text('new\n')
        return dict(loci=1, locus_len=100, ref='A', newick='(A:0.1,B:0.2,C:0.3);',
                    iqtree_cmd=str(Path(stage) / 'concat.aln.fa'),
                    relative=os.path.relpath(stage, args.out))

    def commit(self):
        with patch.object(m, '_build_tree', self.build):
            info = m.do_tree(self.args, self.state)
        self.assertEqual(info, json.loads(self.tree.read_text()))
        self.assertEqual(info['relative'], 'phylo')
        self.assertEqual(info['iqtree_cmd'], str(self.phylo / 'concat.aln.fa'))
        self.assertEqual('new\n', self.old.read_text())
        self.assertEqual(m._current_tree(str(self.out), self.state), info)
        return info

    def test_input_checks_before_change(self):
        with patch.object(m, '_build_tree') as builder:
            self.args.tree_ref = 'invalid'
            with self.assertRaises(SystemExit):
                m.do_tree(self.args, self.state)
            self.args.tree_ref = 'A'
            for stale in ['A' * 100, 'C' * 7]:
                (self.out / 'C.fa').write_text('>chr1\n' + stale + '\n')
                with self.assertRaises(SystemExit):
                    m.do_tree(self.args, self.state)
            builder.assert_not_called()
        self.assertEqual(self.old.read_text(), 'old\n')
        self.assertEqual(json.loads(self.tree.read_text()), {'old': True})

    def test_failed_build_and_failed_publish(self):
        def fail(args, state, stage):
            self.build(args, state, stage)
            raise SystemExit(1)
        with patch.object(m, '_build_tree', fail), self.assertRaises(SystemExit):
            m.do_tree(self.args, self.state)
        self.assertEqual(self.old.read_text(), 'old\n')
        replace = os.replace
        def fail_commit(src, dst):
            if Path(dst) == self.phylo and Path(src).name.startswith('.phylo-build-'):
                raise OSError('simulated rename failure')
            return replace(src, dst)
        with patch.object(m, '_build_tree', self.build), patch.object(os, 'replace', fail_commit):
            with self.assertRaises(OSError):
                m.do_tree(self.args, self.state)
        self.assertEqual(self.old.read_text(), 'old\n')
        self.assertEqual(json.loads(self.tree.read_text()), {'old': True})

    def test_missing_input_during_build(self):
        def lose_fasta(args, state, stage):
            info = self.build(args, state, stage)
            (self.out / 'C.fa').unlink()
            return info
        with patch.object(m, '_build_tree', lose_fasta), self.assertRaises(SystemExit):
            m.do_tree(self.args, self.state)
        self.assertEqual(self.old.read_text(), 'old\n')
        self.assertEqual(json.loads(self.tree.read_text()), {'old': True})

    def test_detect_stale_report(self):
        info = self.commit()
        def hidden(state):
            self.assertIsNone(m._current_tree(str(self.out), state))
        hidden(dict(self.state, genomes=self.genomes[:2]))
        hidden(dict(self.state, alignment_pending=True))
        hidden(dict(self.state, failed_pairs=[['A', 'B']]))
        hidden(dict(self.state, pairs=[['A', 'B']]))
        hidden(dict(self.state, method='lastz'))
        old = self.delta.read_bytes()
        self.delta.write_text(self.delta.read_text().replace('100 0 0 0', '100 1 1 1'))
        hidden(self.state)
        self.delta.write_bytes(old)
        self.tree.write_text(json.dumps(dict(info, newick='(A:1,B:2,D:3);')))
        hidden(self.state)
        self.tree.write_text(json.dumps(info))
        (self.out / 'B.fa').write_text('>chr1\n' + 'T' * 100 + '\n')
        hidden(self.state)

    def test_legacy_tree_and_grouped_taxa(self):
        info = self.commit()
        info.pop('inputs')
        self.tree.write_text(json.dumps(info))
        self.assertEqual(m._current_tree(str(self.out), self.state), info)
        info['methods'] = {'bpp': {'newick': '(AB:0.1,C:0.2);',
                                   'species_map': {'A': 'AB', 'B': 'AB', 'C': 'C'}}}
        self.tree.write_text(json.dumps(info))
        self.assertEqual(m._current_tree(str(self.out), self.state), info)
        os.utime(self.tree, (1, 1))
        self.assertIsNone(m._current_tree(str(self.out), self.state))


if __name__ == '__main__':
    unittest.main()

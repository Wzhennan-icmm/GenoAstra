#!/usr/bin/env python3
"""Cross-platform regression tests for the shared synteny renderer. No aligner needed."""
import argparse
import re
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path.insert(0, str(SCRIPTS))
import mumsyn as m


def track(name, ids):
    return m.Track({"name": name, "seqs": [(i, 12000) for i in ids]}, ids)


def segment(r, q, strand="+", start=1):
    return dict(r=r, q=q, rs=start, re=start+999, qs=start, qe=start+999,
                strand=strand, n=2, aligned=1000, idy=98.7)


class RibbonTests(unittest.TestCase):
    def setUp(self):
        self.out = tempfile.TemporaryDirectory()
        self.addCleanup(self.out.cleanup)
        self.path = Path(self.out.name) / "karyotype.svg"
        self.parser = argparse.ArgumentParser()
        m.add_plot_args(self.parser)
        self.tracks = [track("A", ["chr01", "chr2"]), track("B", ["1", "2"])]
        self.blocks = {"A__B": {"blocks": [
            segment("chr01", "1"), segment("chr2", "2", "-", 1001),
            segment("chr01", "2", "+", 2001), segment("chr2", "1", "-", 3001)]}}

    def draw(self, *options):
        args = self.parser.parse_args(options)
        n = m.plot_karyotype(str(self.path), self.tracks, self.blocks, args)
        svg = ET.parse(self.path).getroot()
        marks = svg.findall(".//{*}g[@id='ribbons']/{*}path")
        self.assertEqual(n, len(marks))
        return marks

    def test_classic_and_mode_parity(self):
        self.draw()
        original = self.path.read_bytes()
        self.draw("--ribbon-palette", "classic")
        self.assertEqual(self.path.read_bytes(), original)
        html = (SCRIPTS / "mumsyn_gui.html").read_text(encoding="utf-8")
        rows = re.findall(r"\['([a-z]+)', '[^']+', ((?:'#[\da-fA-F]{6}', ){3}'#[\da-fA-F]{6}')\]", html)
        self.assertEqual({k: tuple(re.findall(r"#[\da-fA-F]{6}", colors)) for k, colors in rows},
                         {k: v[:4] for k, v in m.RIBBON_PALETTES.items()})
        for name, palette in m.RIBBON_PALETTES.items():
            self.assertEqual(len(set(palette)), len(palette))
            for color in palette:
                self.assertRegex(color, "^#[a-fA-F0-9]{6}$")
            for mode, indexes in (("strand", (0, 0, 1, 1)), ("label", (0, 2, 1, 3)),
                                  ("chrom", (0, 0, 1, 1))):
                with self.subTest(name=name, mode=mode):
                    marks = self.draw("--color-by", mode, "--ribbon-palette", name)
                    self.assertEqual([e.get("fill") for e in marks], [palette[i] for i in indexes])
                    shape = [(e.get("d"), e.find("{*}title").text) for e in marks]
                    before = self.draw("--color-by", mode)
                    self.assertEqual(shape, [(e.get("d"), e.find("{*}title").text) for e in before])

    def test_label_orientation_legend_and_highlight(self):
        self.assertEqual(m.ribbon_label("CHROMOSOME_001"), "1")
        self.assertNotEqual(m.ribbon_label("scaffold1"), m.ribbon_label("1"))
        self.assertNotEqual(m.ribbon_label("chrA01"), m.ribbon_label("A01"))
        self.tracks[1].flip.add("1")
        colors = m.RIBBON_PALETTES["meadow"]
        marks = self.draw("--color-by", "label", "--ribbon-palette", "meadow",
                          "--ribbon-opacity", "0.4", "--highlight", "chr01")
        self.assertEqual([e.get("fill") for e in marks], [colors[2], m.OTHER, colors[1], m.OTHER])
        self.assertEqual([e.get("fill-opacity") for e in marks], ["0.40", "0.12"] * 2)
        svg = ET.parse(self.path).getroot()
        swatches = [e.get("fill") for e in svg.findall(".//{*}rect") if e.get("width") == "12"]
        self.assertEqual(swatches, list(colors[:4]))

    def test_chromosome_propagation(self):
        ids = [str(i) for i in range(1, 14)]
        self.tracks = [track(n, ids) for n in "ABC"]
        self.blocks = {"A__B": {"blocks": [segment("12", "2"), segment("13", "3")]},
                       "C__B": {"blocks": [segment("4", "2")]}}
        marks = self.draw("--color-by", "chrom", "--ribbon-palette", "dusk")
        last = m.RIBBON_PALETTES["dusk"][11]
        self.assertEqual([e.get("fill") for e in marks], [last, m.OTHER, last])
        self.assertEqual([e.get("fill") for e in self.draw("--color-by", "chrom")], [m.OTHER]*3)

    def test_cli_validates_before_modifying_outputs(self):
        cli = [sys.executable, "-B", str(SCRIPTS / "genoastra.py")]
        for command in ("run", "import", "plot"):
            result = subprocess.run(cli+[command, "--help"], capture_output=True, check=True)
            self.assertIn(b"--ribbon-palette", result.stdout)
        self.draw()
        saved = self.path.read_bytes()
        result = subprocess.run(cli+["plot", "-o", self.out.name, "--ribbon-palette", "unknown"],
                                capture_output=True)
        self.assertEqual(result.returncode, 2)
        self.assertIn(b"--ribbon-palette", result.stderr)
        self.assertEqual(self.path.read_bytes(), saved)


if __name__ == "__main__":
    unittest.main()

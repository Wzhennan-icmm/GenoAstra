"""Check exact delta inputs for orthology without invoking external tools."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import mumsyn as m


HEADER = "left.fa right.fa\nNUCMER\n>r q 12 20\n"
MATCH = "1 10 1 10 0 0 0\n0\n"


class OrthologyDelta(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        (self.root / "pairs").mkdir()
        self.delta = self.root / "pairs" / "A__B.filter.delta"

    def parse(self, text, **kwargs):
        self.delta.write_text(text, encoding="utf-8")
        return m.parse_delta_full(self.delta, strict=True, **kwargs)

    def test_forward_reverse_and_swapped_axes(self):
        for start, end, strand in [(4, 10, "+"), (10, 4, "-")]:
            body = "2 8 %d %d 4 4 0\n3\n1\n-2\n-1\n0\n" % (start, end)
            alns = self.parse(HEADER + body, ref_lengths=[["r", 12]], query_lengths={"q": 20})
            direct = m.CoverIndex(alns, True)
            swapped = m.CoverIndex(alns, False)
            self.assertEqual(direct.map("r", 2, 8, True)[:4], ("q", 4, 10, strand))
            self.assertEqual(swapped.map("q", 4, 10, True)[:4], ("r", 2, 8, strand))
            self.assertIsNone(direct.map("r", 4, 8, True))
            self.assertIsNone(swapped.map("q", 7, 10, True))

    def test_terminal_gaps_and_multiple_records(self):
        text = HEADER + MATCH + "1 4 1 4 2 2 0\n1\n-4\n0\n>r q2 12 8\n1 8 8 1 0 0 0\n0\n"
        alns = self.parse(text, query_lengths={"q": 20, "q2": 8})
        self.assertEqual(len(alns), 3)
        self.assertEqual(alns[1].project_window(2, 4, True, True)[:4], ("q", 1, 3, "+"))
        self.assertIsNone(m.CoverIndex(alns, True).map("r", 2, 4, True))

    def test_approximate_pair_markers(self):
        (self.delta.parent / "A__B.coords_only").touch()
        with self.assertRaisesRegex(ValueError, "approximate"):
            self.parse(HEADER + MATCH)
        (self.delta.parent / "A__B.coords_only").unlink()
        state = self.root / "mumsyn.json"
        state.write_text(json.dumps({"run": {"coords_only": [["A", "B"]]}}))
        with self.assertRaisesRegex(ValueError, "approximate"):
            self.parse(HEADER + MATCH)
        state.write_text(json.dumps({"run": {"coords_only": [["A", "C"]]}}))
        self.assertEqual(len(self.parse(HEADER + MATCH)), 1)

    def test_fasta_indices(self):
        for kwargs in ({"ref_lengths": {"r": 13}}, {"query_lengths": {"q": 19}},
                       {"query_lengths": {"other": 20}}, {"ref_lengths": {}},
                       {"ref_lengths": [("r", 12), ("r", 12)]}):
            with self.subTest(kwargs=kwargs), self.assertRaisesRegex(ValueError, "FASTA"):
                self.parse(HEADER + MATCH, **kwargs)

    def test_bad_headers_and_inconsistent_lengths(self):
        for text in ("", "left.fa right.fa\n", HEADER, HEADER.replace("NUCMER", "PROMER") + MATCH,
                     HEADER.replace(">r q 12 20", "") + MATCH,
                     HEADER.replace("12 20", "12") + MATCH, HEADER.replace("12 20", "12 0") + MATCH,
                     HEADER + MATCH + ">r q 11 20\n" + MATCH, HEADER + MATCH + ">r q 12 21\n" + MATCH,
                     HEADER + MATCH + ">r q 12 20\n", HEADER + ">r q 12 20\n" + MATCH):
            with self.subTest(text=text), self.assertRaisesRegex(ValueError, "invalid delta"):
                self.parse(text)

    def test_illegal_coordinates_indels_and_counts(self):
        for body in ("1 13 1 13 0 0 0\n0\n", "0 9 1 10 0 0 0\n0\n", "10 1 1 10 0 0 0\n0\n",
                     "1 10 21 12 0 0 0\n0\n", "1 10 9 0 0 0 0\n0\n",
                     "1 10 1 5 0 0 0\n0\n", "1 10 5 1 0 0 0\n0\n",
                     "1 10 1 9 1 1 0\n11\n0\n", "1 9 10 1 1 1 0\n-11\n0\n",
                     "1 4 1 4 2 2 0\n5\n-1\n0\n", "1 1 1 1 2 2 0\n1\n-1\n0\n",
                     "1 10 1 10 -1 0 0\n0\n", "1 10 1 10 11 0 0\n0\n",
                     "1 10 1 10 0 0 bad\n0\n", "1 10 1 10 0 0 0\nbad\n0\n",
                     "1 10 1 10 0 0 0\n0 0\n", "0\n"):
            with self.subTest(body=body), self.assertRaisesRegex(ValueError, "invalid delta"):
                self.parse(HEADER + body)

    def test_incomplete_competitor_never_becomes_unique(self):
        second = "1 10 11 20 0 0 0\n"
        for tail in ("", "2\n", MATCH, ">r q 12 20\n" + MATCH):
            with self.subTest(tail=tail), self.assertRaisesRegex(ValueError, "terminating 0"):
                self.parse(HEADER + MATCH + second + tail)
        with self.assertRaises(ValueError):
            self.parse(HEADER + MATCH + second)
        self.assertEqual(len(m.parse_delta_full(self.delta)), 1)  # compatibility default
        both = self.parse(HEADER + MATCH + second + "0\n")
        self.assertIsNone(m.CoverIndex(both, True).map("r", 1, 10, True))


if __name__ == "__main__":
    unittest.main()

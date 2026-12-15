#!/usr/bin/env python3
"""Regression cases for clipped BLAST alignments and tandem copy chains."""
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import genoastra_orthology as s


def hit(a, b, x, y, identity=95, btop="", chrom="1"):
    return chrom, s.HSP(a, b, x, y, identity, 100, btop)


class Expected(unittest.TestCase):
    def test_outside_query_bases_do_not_rescue_expected(self):
        # Only 640 of 1000 query bases overlap the 800 bp predicted site.
        for strand, x, y in [("+", 261, 1060), ("-", -1060, -261)]:
            region = s.Region("1", 101, 900, strand)
            for trace in ("", "800"):
                matches = [hit(1, 800, x, y, btop=trace)]
                self.assertFalse(s.assess(matches, 1000, region)["expected"])
                row = s.assess(matches, 1000, region, coverage=64)
                self.assertEqual((row["expected_qbp"], row["expected_target_bp"]), (640, 640))

    def test_clipping_respects_gaps_at_both_edges(self):
        # q3 has no target base, t106 has no query base, q7/t107 mismatch.
        for offset in (0, -211):
            h = s.HSP(1, 10, 101+offset, 110+offset, 73, 10, "2A-3-TAC3")
            for a, b, q, r, x, y in [(103, 106, 4, 6, 103, 105), (106, 109, 7, 9, 107, 109),
                                      (102, 109, 2, 9, 102, 109)]:
                clipped = s._clip_expected(h, a+offset, b+offset)
                self.assertEqual(clipped[:4], (q, r, x+offset, y+offset))
            self.assertIsNone(s._clip_expected(h, 106+offset, 106+offset))

    def test_bad_alignment_trace(self):
        for trace in ("999", "1000X", "900--100", "950A-49"):
            h = s.HSP(1, 1000, 1, 1000, 90, 100, trace)
            with self.assertRaisesRegex(ValueError, "BTOP"):
                s._clip_expected(h, 1, 900)

    def test_search_normalizes_reverse_query_and_trace(self):
        key = ("L", "A")
        for strand, start, end, a, b in [("+", 109, 101, 103, 109), ("-", 101, 109, 101, 107)]:
            def search(cmd, cwd, check):
                self.assertIn("btop", cmd[cmd.index("-outfmt")+1].split())
                (Path(cwd)/"hits.tsv").write_text(
                    f"q0 ctg_1 10 10 1 {start} {end} 90 50 1e-20 7A-2\n"
                    "q0 ctg_2 10 1 10 1 10 91 50 1e-20 9AT\n")

            db = ({"ctg_1": "1", "ctg_2": "2"}, 500, {"1", "2"})
            with tempfile.TemporaryDirectory() as td, patch.object(s, "build_db", return_value=db), \
                    patch.object(s.subprocess, "run", search):
                rows, _ = s._search("A", None, None, {key: s.Region("1", a, b, strand)},
                                    {key: b"A"*10}, [key], td, 1, 70, 95, auto=True)
            row, = rows
            self.assertEqual((row["expected_qbp"], row["expected_target_bp"]), (7, 7))
            self.assertEqual((row["effective_copy_identity"], row["other_primary"]), (90, 1))


class Tandem(unittest.TestCase):
    def test_single_and_split_neighbor_agree(self):
        for strand, part1, part2, single in [
            ("+", hit(1, 400, 1011, 1410), hit(401, 1000, 1411, 2010), hit(1, 1000, 1011, 2010)),
            ("-", hit(1, 600, -2010, -1411), hit(601, 1000, -1410, -1011), hit(1, 1000, -2010, -1011))
        ]:
            region = s.Region("1", 101, 1100, strand)
            core = hit(1, 1000, 101, 1100) if strand == "+" else hit(1, 1000, -1100, -101)
            for parts in ([single], [part1, part2]):
                r = s.assess([core] + parts, 1000, region)
                self.assertEqual((r["expected"], r["other_primary"], r["other_qbp"]), (1, 1, 1000))
                self.assertEqual(r["other_hsps"], len(parts))
                self.assertEqual(r["other_location"], f"1:1011-2010({strand})")

    def test_gapped_inner_edge_piece_can_belong_to_a_neighbor(self):
        trace = "90" + "A-"*20 + "90"
        for strand, parts in [
            ("+", [hit(1, 200, 921, 1100, 90, trace), hit(201, 980, 1101, 1880)]),
            ("-", [hit(1, 780, -1880, -1101), hit(781, 980, -1100, -921, 90, trace)])]:
            region = s.Region("1", 101, 1100, strand)
            row = s.assess(parts, 1000, region, auto=True)
            self.assertEqual((row["other_primary"], row["other_hsps"], row["other_qbp"]), (1, 2, 980))
            self.assertEqual(row["other_location"], f"1:921-1880({strand})")

    def test_tandem_union_not_envelope_or_sum(self):
        region = s.Region("1", 1001, 2000, "+")
        for second, shared, ok in [(501, 180, 1), (501, 181, 0),   # gap, union = 900
                                    (351, 170, 1), (351, 171, 0)]:  # overlap, union = 850
            x = 2001-shared
            parts = [hit(1, 400, x, x+399), hit(second, second+499, x+second-1, x+second+498)]
            self.assertEqual(s.assess(parts, 1000, region)["other_chain_only"], ok)

    def test_clean_prefix_survives_longer_overlapping_prefix(self):
        region = s.Region("1", 1001, 2000, "+")
        parts = [hit(1, 300, 1800, 2099), hit(51, 300, 1850, 2099),
                 hit(301, 650, 2100, 2449), hit(651, 1000, 2450, 2799)]
        row = s.assess(parts, 1000, region)
        self.assertEqual((row["other_hsps"], row["other_qbp"]), (3, 950))
        self.assertEqual(row["other_location"], "1:1850-2799(+)")

    def test_opposite_sides_never_join(self):
        region = s.Region("1", 1001, 1100, "+")
        parts = [hit(1, 450, 551, 1000), hit(551, 1000, 1101, 1550)]
        self.assertFalse(s.assess(parts, 1000, region)["other_primary"])


class AdaptiveIdentity(unittest.TestCase):
    def test_minimum_identity_is_applied_to_each_piece(self):
        region = s.Region("1", 101, 1100, "+")
        source = [hit(1, 500, 101, 600, 84), hit(501, 1000, 601, 1100, 74)]
        for auto, ident, effective, competing in [(False, 77, 80, 0), (True, 74, 74, 1),
                                                 (True, 73.999, 74, 0)]:
            copy = [hit(1, 500, 1, 500, chrom="2"), hit(501, 1000, 501, 1000, ident, chrom="2")]
            row = s.assess(source + copy, 1000, region, auto=auto)
            self.assertEqual(row["expected_min_identity"], 74)
            self.assertEqual((row["effective_copy_identity"], row["other_primary"]),
                             (effective, competing))

    def test_requested_ceiling_floor_and_no_expected(self):
        region = s.Region("1", 101, 1100, "+")
        for ident, threshold in [(99, 80), (70, 70), (None, 80)]:
            source = [] if ident is None else [hit(1, 1000, 101, 1100, ident)]
            row = s.assess(source, 1000, region, identity=80, auto=True)
            self.assertEqual(row["expected_min_identity"], ident or ".")
            self.assertEqual(row["effective_copy_identity"], threshold)


if __name__ == "__main__":
    unittest.main()

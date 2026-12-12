#!/usr/bin/env python3
"""Tests of mumsyn diff (differences between the alignment methods).

Usage: diff_stats_test.py PATH/TO/mumsyn

1. The statistics against known values: exact McNemar, chi-square tail
   (closed form for 1 and 3 degrees of freedom), Cochran Q, Wilson interval,
   Benjamini-Hochberg, Cohen kappa, block bootstrap weights, intervals and
   breakpoints, position mapping through indels.
2. diff_methods on a constructed result of two methods with known answers:
   method m2 misses 2 kb in every 10 kb that m1 aligns, and maps half of the
   rest 2 kb away from m1.
"""
import argparse
import importlib.machinery
import importlib.util
import json
import math
import os
import shutil
import sys
import tempfile


def load(path):
    loader = importlib.machinery.SourceFileLoader("mumsyn_under_test", path)
    spec = importlib.util.spec_from_loader("mumsyn_under_test", loader)
    m = importlib.util.module_from_spec(spec)
    loader.exec_module(m)
    return m


bad = []


def close(name, got, want, tol):
    if got != got or abs(got - want) > tol:
        bad.append("%s: %r, expected %r (+- %g)" % (name, got, want, tol))


def statistics(m):
    close("McNemar 28/0", m.mcnemar_exact(28, 0), 2 * 0.5 ** 28, 1e-15)
    close("McNemar 5/5", m.mcnemar_exact(5, 5), 1.0, 1e-12)
    # 2 * P(X <= 3), X ~ Bin(15, 0.5) = 2 * 576 / 32768
    close("McNemar 3/12", m.mcnemar_exact(3, 12), 2 * 576 / 32768.0, 1e-12)
    for x in (0.5, 3.841458820694124, 10.0, 84.0):
        close("chi2 sf df=1 x=%g" % x, m.chi2_sf(x, 1), math.erfc(math.sqrt(x / 2)), 1e-12 + 1e-9 * math.erfc(math.sqrt(x / 2)))
        want3 = math.erfc(math.sqrt(x / 2)) + math.sqrt(2 * x / math.pi) * math.exp(-x / 2)
        close("chi2 sf df=3 x=%g" % x, m.chi2_sf(x, 3), want3, 1e-12 + 1e-9 * want3)
    close("chi2 sf df=2 x=6", m.chi2_sf(6.0, 2), math.exp(-3.0), 1e-12)
    # Cochran Q: 28 units 1,1,0,1; 336 units 1,1,1,1; 3 units 0,0,0,0 -> Q = 84
    rows = [[1, 1, 0, 1]] * 28 + [[1, 1, 1, 1]] * 336 + [[0, 0, 0, 0]] * 3
    Q, p = m.cochran_q(rows)
    close("Cochran Q", Q, 84.0, 1e-9)
    close("Cochran p", p, m.chi2_sf(84.0, 3), 1e-20)
    Q, p = m.cochran_q([[1, 1, 1]] * 5 + [[0, 0, 0]] * 5)
    close("Cochran Q identical methods", Q, 0.0, 1e-12)
    lo, hi = m.wilson(5, 10)
    close("Wilson low", lo, 0.2365931, 1e-6)
    close("Wilson high", hi, 0.7634069, 1e-6)
    q = m.bh_adjust([0.01, 0.04, 0.03, 0.005])
    for g, w in zip(q, [0.02, 0.04, 0.04, 0.02]):
        close("BH", g, w, 1e-12)
    close("kappa", m.cohen_kappa(list("aabb"), list("abbb")), 0.5, 1e-12)
    X = [[1.0, float(k)] for k in range(37)]
    for s in m.block_bootstrap(X, 50, 7):
        close("bootstrap weights", s[0], 37.0, 1e-9)
    u = m.merge_intervals([("c", 1, 10), ("c", 5, 20), ("c", 30, 40), ("d", 1, 5)])
    if u != {"c": [(1, 20), (30, 40)], "d": [(1, 5)]}:
        bad.append("merge_intervals %s" % u)
    v = m.merge_intervals([("c", 15, 35)])
    close("intersection", m.interval_intersect_len(u, v), 6 + 6, 0)
    ok, n = m.bp_recall({"c": [100, 5000]}, {"c": [130, 9000]}, 50)
    if (ok, n) != (1, 2):
        bad.append("breakpoint recall %s" % ((ok, n),))
    # mapping through indels: reference 1..20 vs query 101..120 with one
    # reference base deleted after 5 matches (delta 6) and one query base
    # inserted after 4 more matches (delta -5)
    a = m.DeltaAln("r", "q", 1, 20, 101, 120, 2, [6, -5])
    idx = m.PosIndex([a], True)
    got = [idx.map("r", p)[0][1] for p in (1, 5, 7, 10, 11, 20)]
    if got != [101, 105, 106, 109, 111, 120]:
        bad.append("ref -> query mapping %s" % got)
    back = m.PosIndex([a], False)
    if back.map("q", 111)[0][1] != 11 or back.map("q", 101)[0][1] != 1:
        bad.append("query -> ref mapping")
    if m.maps_agree([("q", 100, "+", 99)], [("q", 108, "+", 98)], 10) is not True or \
       m.maps_agree([("q", 100, "+", 99)], [("q", 100, "-", 98)], 10) is not False:
        bad.append("maps_agree")


def write_delta(path, alns):
    with open(path, "w") as f:
        f.write("A.fa B.fa\nNUCMER\n")
        cur = None
        for r, q, s1, e1, s2, e2 in alns:
            if (r, q) != cur:
                f.write(">%s %s 100000 100000\n" % (r, q))
                cur = (r, q)
            f.write("%d %d %d %d 0 0 0\n0\n" % (s1, e1, s2, e2))


def write_blocks(path, blocks):
    with open(path, "w") as f:
        f.write("#A_seq\tstart\tend\tB_seq\tstart\tend\tstrand\talignments\taligned_bp\tidentity\n")
        for b in blocks:
            f.write("%s\t%d\t%d\t%s\t%d\t%d\t%s\t1\t%d\t99.00\n" % (b + (b[2] - b[1] + 1,)))


def end_to_end(m):
    d = tempfile.mkdtemp(prefix="diff_test_")
    try:
        genomes = [{"name": "A", "path": "A.fa", "lens": {"a1": 100000}},
                   {"name": "B", "path": "B.fa", "lens": {"b1": 100000}}]
        with open(os.path.join(d, "mumsyn.json"), "w") as f:
            json.dump({"methods": ["m1", "m2"], "genomes": genomes, "pairs": [["A", "B"]]}, f)
        # m1: a1 1-100000 -> b1 1-100000
        # m2: 8 kb aligned in every 10 kb (80%); the first 5 segments at the
        # same place as m1, the last 5 shifted by 2 kb (agreement 50%)
        segs = [(i * 10000 + 1, i * 10000 + 8000, 0 if i < 5 else 2000) for i in range(10)]
        aln = {"m1": [("a1", "b1", 1, 100000, 1, 100000)],
               "m2": [("a1", "b1", s, e, s + o, e + o) for s, e, o in segs]}
        blocks = {"m1": [("a1", 1, 100000, "b1", 1, 100000, "+")],
                  "m2": [("a1", s, e, "b1", s + o, e + o, "+") for s, e, o in segs]}
        for k in ("m1", "m2"):
            os.makedirs(os.path.join(d, k, "pairs"))
            with open(os.path.join(d, k, "mumsyn.json"), "w") as f:
                json.dump({"genomes": genomes}, f)
            write_delta(os.path.join(d, k, "pairs", "A__B.filter.delta"), aln[k])
            write_blocks(os.path.join(d, k, "pairs", "A__B.blocks.tsv"), blocks[k])
        args = argparse.Namespace(diff_samples=40000, diff_tolerance=10, diff_window=0, diff_bootstrap=200,
                                  diff_bp_tolerance=1000, diff_seed=3, diff_delta="filtered")
        r = m.diff_methods(d, args)
        ab = [x for x in r["pairs"] if x["direction"] == "A>B"][0]
        close("coverage m1", ab["cov1"], 1.0, 1e-12)
        close("coverage m2", ab["cov2"], 0.8, 0.01)
        close("coverage difference", ab["cov_diff"][0], 0.2, 0.01)
        if not (ab["cov_diff"][1] > 0 and ab["q_cov"] < 0.05):
            bad.append("coverage difference not significant: %s q %s" % (ab["cov_diff"], ab["q_cov"]))
        close("Jaccard", ab["jaccard"][0], 0.8, 0.01)
        close("concordance", ab["concordance"][0], 0.5, 0.012)
        lo, hi = ab["concordance"][1:3]
        if not (lo <= 0.5 <= hi):
            bad.append("concordance interval [%.4f, %.4f] does not contain 0.5" % (lo, hi))
        ba = [x for x in r["pairs"] if x["direction"] == "B>A"][0]
        # on B: m2 covers 80% too, and agrees with m1 on the first 5 segments
        close("B coverage m2", ba["cov2"], 0.8, 0.01)
        close("B concordance", ba["concordance"][0], 0.5, 0.012)
        blk = r["blocks"][0]
        close("block Jaccard A", blk["jaccard_a"], 0.8, 1e-9)
        # breakpoints on A: m1 none (sequence ends); m2: 9 starts and 10 ends
        if (blk["bp1_a"], blk["bp2_a"]) != (0, 19):
            bad.append("breakpoints on A %s" % ((blk["bp1_a"], blk["bp2_a"]),))
        sub = dict((",".join(x["methods"]), x["frac"]) for x in r["subsets"] if x["direction"] == "A>B")
        close("aligned by both", sub.get("m1,m2", 0), 0.8, 0.01)
        close("aligned by m1 only", sub.get("m1", 0), 0.2, 0.01)
        for f in ("report.html", "diff_pairs.tsv", "diff_methods.tsv", "diff_blocks.tsv", "diff_matrix.svg",
                  "diff_upset.svg", "diff_coverage.svg", "diff.json"):
            if not os.path.isfile(os.path.join(d, "diff", f)):
                bad.append("missing diff/" + f)
        json.load(open(os.path.join(d, "diff", "diff.json")))  # strict JSON (no NaN)
    finally:
        shutil.rmtree(d, ignore_errors=True)


def main():
    m = load(sys.argv[1])
    m.log = lambda msg: None
    statistics(m)
    end_to_end(m)
    if bad:
        print("\n".join(bad))
        return 1
    print("mumsyn diff: statistics and a constructed two-method comparison: OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Unit tests of the dot plots of mumsyn (mumsyn dotplot, nucmer --dotplot):
axis coordinates of regions and reverse complemented sequences, clipping of
the alignments to the regions, regions syntax, ordering and orientation of
contigs, zoom on one genome, delta / PAF reading, the SVG drawn.

Usage: dotplot_test.py [path/to/mumsyn.py]
"""
import argparse
import importlib.machinery
import json
import os
import re
import shutil
import sys
import tempfile

here = os.path.dirname(os.path.abspath(__file__))
path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "..", "scripts", "mumsyn.py")
m = importlib.machinery.SourceFileLoader("mumsyn_dotplot_test", path).load_module()
m.log = lambda msg: None
fails = 0


def check(cond, what):
    global fails
    print("%s %s" % ("ok  " if cond else "FAIL", what))
    if not cond:
        fails += 1


def dies(f, *a):
    try:
        f(*a)
    except SystemExit:
        return True
    return False


# axes: whole sequences, regions, reverse complemented sequences (edge coordinates)
X = m.DotAxis("A", [("c1", 1, 100, False), ("c2", 1, 50, True)], {"c1": 100, "c2": 50})
check(X.total == 150 and X.coord("c1", 0) == 0 and X.coord("c1", 100) == 100, "axis: first sequence")
check(X.coord("c2", 0) == 150 and X.coord("c2", 50) == 100, "axis: reverse complemented sequence runs backwards")
check(X.span("c2", 10, 20) == (130, 140) and X.span("c3", 1, 5) is None, "axis: span of an interval")
check(X.label("c2") == "c2 (-)" and X.whole("c1"), "axis: labels")
R = m.DotAxis("A", [("c1", 21, 60, False)], {"c1": 100})
check(R.total == 40 and R.coord("c1", 20) == 0 and R.span("c1", 0, 30) == (0, 10) and R.label("c1") == "c1:21-60",
      "axis: region of a sequence")

# alignments mapped and clipped
Y = m.DotAxis("B", [("d1", 1, 200, False)], {"d1": 200})
a = m.Aln("c1", "d1", 11, 40, 101, 130, "+", 99.0)
check(m.dot_map(a, X, Y) == (10, 100, 40, 130), "forward alignment")
b = m.Aln("c1", "d1", 11, 40, 101, 130, "-", 99.0)
check(m.dot_map(b, X, Y) == (10, 130, 40, 100), "reverse alignment: query decreasing")
c = m.Aln("c2", "d1", 1, 10, 1, 10, "+", 99.0)
x0, y0, x1, y1 = m.dot_map(c, X, Y)
check((x0, x1) == (150, 140) and (x1 - x0) * (y1 - y0) < 0, "alignment on a reverse complemented sequence: drawn reversed")
xc = m.dot_map(a, R, Y)
check(xc == (0, 110, 20, 130), "alignment clipped to a region (start cut)")
check(m.dot_map(m.Aln("c1", "d1", 70, 90, 1, 21, "+", 99.0), R, Y) is None, "alignment outside the region dropped")
check(m.dot_map(a, Y, X, swap=True) == (100, 10, 130, 40), "swap: query along X")

# regions syntax
lens = {"chr1": 5000000, "chr2": 300000, "ctg:7": 900}
check(m.parse_regions("chr1:1.5M-2M,chr2,ctg:7", lens, "t") ==
      [("chr1", 1500000, 2000000), ("chr2", 1, 300000), ("ctg:7", 1, 900)], "regions: M suffix, whole sequences, ':' in names")
check(m.parse_regions("chr1:4000000-,chr2:-100k", lens, "t") == [("chr1", 4000000, 5000000), ("chr2", 1, 100000)],
      "regions: open ends")
check(dies(m.parse_regions, "chr9", lens, "t") and dies(m.parse_regions, "chr1:5-3", lens, "t")
      and dies(m.parse_regions, "chr1:x-y", lens, "t"), "regions: unknown sequence, empty or bad range rejected")
check(m.fmt_pos(1500000) == "1.5M" and m.fmt_pos(2000) == "2k" and m.fmt_pos(1234567) == "1234567"
      and m.parse_pos("2.5k") == 2500, "compact positions")
check([t for t in m.natural_key("chr10")] > [t for t in m.natural_key("chr9")], "natural order of names")

# contigs ordered and oriented after the reference
ref = m.DotAxis("R", [("r1", 1, 1000, False)], {"r1": 1000})
ctg = m.DotAxis("Q", [("k1", 1, 300, False), ("k2", 1, 300, False), ("k3", 1, 300, False), ("k4", 1, 100, False)],
                {"k1": 300, "k2": 300, "k3": 300, "k4": 100})
alns = [m.Aln("r1", "k1", 701, 1000, 1, 300, "+", 99.0), m.Aln("r1", "k2", 1, 300, 1, 300, "-", 99.0),
        m.Aln("r1", "k3", 351, 650, 1, 300, "+", 99.0)]
L = m.dot_layout(ref, ctg, alns)
check([it[0] for it in L.items] == ["k2", "k3", "k1", "k4"] and L.at["k2"][3] and not L.at["k3"][3]
      and not L.at["k4"][3], "layout: contigs in reference order, reverse one flipped, unaligned last")
segs = m.dot_segments(alns, ref, L, argparse.Namespace(dot_min_len=0, dot_min_idy=0))
check(all((s[2] - s[0]) * (s[3] - s[1]) > 0 for s in segs), "layout: every alignment on the diagonal")
_, Z = m.restrict_axis(m.DotAxis("R", [("r1", 1, 320, False)], {"r1": 1000}), ctg, alns,
                       argparse.Namespace(dot_min_len=0, dot_min_idy=0))
check([it[0] for it in Z.items] == ["k2"], "zoom on one genome: the other axis keeps the aligned sequences")
lo, hi = m.dot_identity_range([(90.0, 100), (95.0, 100), (99.5, 100)])
cf = m.dot_colorf("identity", lo, hi)
check(lo == 90 and hi == 100 and cf(0, 0, 1, 1, m.Aln("r", "q", 1, 2, 1, 2, "+", 80.0)) == m.DOT_FWD_RAMP[0]
      and cf(0, 0, 1, 1, m.Aln("r", "q", 1, 2, 1, 2, "+", 100.0)) == m.DOT_FWD_RAMP[-1]
      and cf(0, 1, 1, 0, m.Aln("r", "q", 1, 2, 1, 2, "-", 95.0)) == m.DOT_REV_RAMP[4],
      "identity colors: lightness for the identity, hue for the strand as drawn")
check(len(m.DOT_FWD_RAMP) == len(m.DOT_REV_RAMP) == 9 and m.weighted_median([(90, 1), (95, 5), (99, 1)]) == 95
      and m.covered([(0, 10), (5, 20), (30, 40)]) == 30, "identity ramps, weighted median, covered length")

# local identity in windows, from the sequences (both strands; numpy or not)
random_ = __import__("random")
random_.seed(1)
ref = "".join(random_.choice("ACGT") for _ in range(1000))
qry = list(ref[:500] + ref[520:])                 # 20 bases of the reference deleted in the query
for p in range(9, 100, 10):                        # 10 substitutions in the first 100 bases
    qry[p] = "A" if qry[p] != "A" else "C"
qry = "".join(qry)
deltas = [501] + [1] * 19                          # reference bases 501-520 against gaps
fwd = m.DeltaAln("r", "q", 1, 1000, 1, 980, 30, deltas)
rc = m.DeltaAln("r", "qrc", 1, 1000, 980, 1, 30, deltas)
seqs_q = {"q": qry, "qrc": qry.translate(m.COMP)[::-1]}
for use_np in (True, False):
    saved = m._np
    if not use_np:
        m._np = None
    ch = m.local_identity([fwd, rc], {"r": ref}, seqs_q, 100)
    m._np = saved
    f = [c for c in ch if c.q == "q"]
    r = [c for c in ch if c.q == "qrc"]
    want = [90.0, 100, 100, 100, 100, 80.0, 100, 100, 100, 100]
    check([c.idy for c in f] == want and [c.idy for c in r] == want and f[5].rs == 501 and f[5].re == 600
          and r[0].strand == "-" and r[0].qe == 980,
          "local identity (%s): substitutions and deletion in their windows, both strands"
          % ("numpy" if use_np else "pure Python"))
check(m.dot_local(argparse.Namespace(dot_identity="alignment"), "x.delta", "a.fa", "b.fa", None, None) == (None, None)
      and m.dot_local(argparse.Namespace(dot_identity="local"), __file__, "/nonexistent.fa", "b.fa", None, None)
      == (None, None), "local identity off, or without the FASTA files")

# files
d = tempfile.mkdtemp()
with open(os.path.join(d, "x.delta"), "w") as f:
    f.write("/data/genomes/A.fasta.gz /data/B.fa\nNUCMER\n>r1 q1 1000 800\n1 300 1 300 3 3 0\n0\n"
            ">r1 q2 1000 500\n501 700 200 1 2 2 0\n0\n")
with open(os.path.join(d, "x.paf"), "w") as f:
    f.write("q1\t800\t0\t300\t+\tr1\t1000\t0\t300\t297\t300\t60\ttp:A:P\n"
            "q2\t500\t0\t200\t-\tr1\t1000\t500\t700\t198\t200\t60\n")
check(m.alignment_kind(os.path.join(d, "x.delta")) == "delta" and m.alignment_kind(os.path.join(d, "x.paf")) == "paf",
      "delta / PAF recognized")
al, lr, lq, files = m.read_delta_dot(os.path.join(d, "x.delta"))
al2, lr2, lq2 = m.read_paf(os.path.join(d, "x.paf"))
key = lambda v: sorted((z.r, z.q, z.rs, z.re, z.qs, z.qe, z.strand) for z in v)
check(key(al) == key(al2) and lr == lr2 == {"r1": 1000} and lq == lq2 == {"q1": 800, "q2": 500},
      "delta and PAF give the same alignments and lengths")
check(m.genome_label(files[0]) == "A" and m.genome_label(files[1]) == "B", "genome names from the delta header")
opts = argparse.Namespace(dot_size=300, dot_line=1.5, dot_aspect=False, dot_color="strand", dot_min_len=0,
                          dot_min_idy=0)
Xf = m.file_axis("A", lr, None, "name", 500, "t")
Yf = m.file_axis("B", lq, None, "name", 500, "t")
svgp = os.path.join(d, "x.svg")
n = m.draw_dotplot(svgp, Xf, Yf, al, opts, tracks={"x": [("r1", 801, 900, 1.0)], "y": []})
txt = open(svgp).read()
check(n == 2 and txt.count("M") >= 2 and m.FORWARD in txt and m.REVERSE in txt and "private regions" in txt
      and ">q1<" in txt and ">r1<" in txt, "SVG: both strands, labels, private regions along the axis")
opts.dot_color, opts.dot_min_len = "identity", 250
n = m.draw_dotplot(svgp, Xf, Yf, al, opts)
txt = open(svgp).read()
check(n == 1 and "1 alignment &gt;= 250 bp" in txt and "identity (%)" in txt and "median 99%" in txt
      and "mean 99.00%, median 99.00%" in txt
      and "aligned bp" in txt and "A: 300 bp aligned (30.0%)" in txt, "SVG: identity colors, panel, coverage, minimum length")
opts.dot_min_len = 0
m.draw_dotplot(svgp, Xf, Yf, al, opts)
txt = open(svgp).read()
check("A r1:1-300 / B q1:1-300, same strand, 300 bp, 99.00% identity" in txt and "opposite strand" in txt
      and txt.count("<line") >= 2, "SVG: tooltip of each alignment (coordinates, strand, length, identity)")
opts.dot_panel, opts.dot_hover = "none", 0
m.draw_dotplot(svgp, Xf, Yf, al, opts)
txt = open(svgp).read()
check("identity (%)" not in txt and "same strand" not in txt, "SVG: --dot-panel none, --dot-hover 0")
hp = os.path.join(d, "x.html")
opts.dot_panel, opts.dot_hover, opts.dot_min_len = "identity", 2000, 0
m.write_dot_html(hp, Xf, Yf, al, opts, tracks={"x": [("r1", 801, 900, 1.0)], "y": []})
page = open(hp).read()
blob = re.search(r'<script type="application/json" id="dotdata">(.*?)</script>', page, re.S).group(1)
dd = __import__("json").loads(blob)
check("__DOT" not in page and "var DotPlot" in page and len(dd["alns"]) == 24 and dd["x"]["items"][0][1] == "r1"
      and dd["tracks"]["x"] == [800, 900, 1] and dd["meta"]["lo"] <= dd["meta"]["hi"] and "导出 PDF" in page,
      "interactive HTML page: viewer, data (alignments, axes, private regions), export buttons")
gp = os.path.join(d, "g.svg")
m.draw_dot_grid(gp, [Xf, Yf, m.DotAxis("C", [("z", 1, 10, False)])], {("A", "B"): al}, opts)
g = open(gp).read()
check("not aligned" in g and g.count("<path") >= 1, "grid: aligned and missing pairs")
shutil.rmtree(d, ignore_errors=True)

# pages holding only some of the alignments: the selection (by region and orientation), the window queries of the
# pages served by mumsyn-gui (DotSource) against a scan of the delta file
import random
rng = random.Random(3)
d = tempfile.mkdtemp()
RL = {"r1": 200000, "r2": 150000, "r3": 90000}
QL = {"q1": 120000, "q2": 100000, "q3": 80000, "q4": 60000}
by = {}
for i in range(3000):
    r, q = rng.choice(sorted(RL)), rng.choice(sorted(QL))
    L = rng.choice([50, 300, 2000, 20000])
    rs, qs, rev = rng.randint(1, RL[r] - L), rng.randint(1, QL[q] - L), rng.random() < 0.3
    by.setdefault((r, q), []).append((rs, rs + L - 1, qs + L - 1 if rev else qs, qs if rev else qs + L - 1, rng.randint(0, L // 20)))
lines = ["/x/A.fa /x/B.fa", "NUCMER"]
for (r, q), L in sorted(by.items()):
    lines.append(">%s %s %d %d" % (r, q, RL[r], QL[q]))
    for a in L:
        lines += ["%d %d %d %d %d %d 0" % (a + (a[4],)), "0"]
dp = os.path.join(d, "w.delta")
open(dp, "w").write("\n".join(lines) + "\n")
src, everything = m.DotSource(dp), m.parse_delta(dp)
bad = 0
for t in range(200):
    swap = t % 3 == 0
    XS, YS = (QL, RL) if swap else (RL, QL)
    xr = [(c, a, a + rng.randint(100, 60000)) for c in rng.sample(sorted(XS), rng.randint(1, len(XS))) for a in [rng.randint(1, XS[c])]]
    yr = [(c, a, a + rng.randint(100, 60000)) for c in rng.sample(sorted(YS), rng.randint(1, len(YS))) for a in [rng.randint(1, YS[c])]]
    ml, mi = rng.choice([0, 0, 1000]), rng.choice([0.0, 0.0, 97.0])
    res = src.query(xr, yr, swap, ml, mi)
    want = []
    for a in everything:
        xs, xe, xq, ys, ye, yq = (a.qs, a.qe, a.q, a.rs, a.re, a.r) if swap else (a.rs, a.re, a.r, a.qs, a.qe, a.q)
        if a.rlen >= ml and a.idy >= mi and any(c == xq and xs <= e and xe >= b for c, b, e in xr) and \
                any(c == yq and ys <= e and ye >= b for c, b, e in yr):
            want.append((a.r, a.rs, a.re, a.q, a.qs, a.qe))
    R = res["recs"]
    got = [(res["names"][R[k]], R[k + 1], R[k + 2], res["names"][R[k + 3]], R[k + 4], R[k + 5]) for k in range(0, len(R), 8)]
    bad += sorted(got) != sorted(want)
check(bad == 0, "window queries (DotSource): 200 views, both axis orientations, filters: equal to a scan of the delta file")
check(src.query([("r1", 1, RL["r1"])], [(c, 1, QL[c]) for c in QL], limit=10).get("over", 0) > 10,
      "window queries: more than the limit, the count only")
X = m.DotAxis("A", [(c, 1, RL[c], False) for c in sorted(RL)], RL)
Y = m.DotAxis("B", [(c, 1, QL[c], c == "q2") for c in sorted(QL)], QL)
segs = sorted(m.dot_segments(everything, X, Y, argparse.Namespace(dot_min_len=0, dot_min_idy=0)), key=lambda t: -t[4].rlen)
G = 64


def cell(t):
    x0, y0, x1, y1, a = t
    cx = min(G - 1, max(0, int((x0 + 0.5 * (x1 - x0)) / X.total * G)))
    cy = min(G - 1, max(0, int((y0 + 0.5 * (y1 - y0)) / Y.total * G)))
    return (cy * G + cx) * 2 + (0 if (x1 - x0) * (y1 - y0) >= 0 else 1)
kept = m.dot_thin(segs, X, Y, 2900)
groups = {}
for k, t in enumerate(segs):
    groups.setdefault(cell(t), []).append(k)
ks = set(segs.index(t) for t in kept)
first = all(any(k in ks for k in g) and all(k in ks for k in g[:1]) for g in groups.values())
check(len(kept) == 2900 and first and set(map(cell, kept)) == set(groups),
      "a page holding 2,900 of 3,000 alignments: every cell and orientation kept, its longest alignment first")
m.DOT_HTML_MAX_ALNS = 500
hp = os.path.join(d, "w.html")
m.write_dot_html(hp, X, Y, everything, argparse.Namespace(dot_min_len=0, dot_min_idy=0, dot_line=1.6, dot_aspect=False),
                 src=dp, approx=True)
J = json.loads(re.search(r'id="dotdata">(.*?)</script>', open(hp).read(), re.S).group(1).replace("<\\/", "</"))
check(len(J["alns"]) == 500 * 12 and J["meta"]["total"] == 3000 and J["meta"]["src"] == "w.delta" and J["approx"] is True,
      "page holding 500 of 3,000 alignments: the total, its delta file (window queries), approximate positions")
shutil.rmtree(d, ignore_errors=True)
print("all checks passed" if not fails else "%d check(s) failed" % fails)
sys.exit(1 if fails else 0)

#!/usr/bin/env python3
"""Render all direct chromosome comparisons. Requires Python 3.9+.

    python3 examples/primates/multispecies/plot_matrix.py --data multi --out figures

The lower triangle uses every link, including short links. The upper triangle
shows the number of sampled shared anchors for each pair, before chaining.
Coordinates on each axis run through the named chromosomes of one assembly in
natural label order and native orientation, with no added gaps.
"""
import argparse
import csv
import itertools
import math
import re
from collections import defaultdict
from html import escape
from pathlib import Path
from xml.etree import ElementTree

NAVY, GREY, TEAL = "#112F49", "#455E70", "#067969"
FORWARD, REVERSE = "#1563A0", "#D55026"
CELL, LEFT, TOP, PAD = 150, 394, 307, 8
SIDE = CELL - 2*PAD
HEAT = [(237, 247, 245), (181, 225, 210), (83, 183, 164),
        (14, 132, 128), (5, 90, 101), (14, 56, 77)]


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def chrom_key(name):
    return [int(x) if i % 2 else x.upper()
            for i, x in enumerate(re.split(r"(\d+)", name))]


def palette(t):
    k = min(len(HEAT)-1, max(0, t*(len(HEAT)-1)))
    a = min(len(HEAT)-2, int(k))
    color = [round(x+(y-x)*(k-a)) for x, y in zip(HEAT[a], HEAT[a+1])]
    return "#" + "".join("%02x" % v for v in color)


def compact(v):
    if v >= 1e6:
        return f"{v/1e6:.2f}M"
    return f"{int(round(v)):,}"


class Drawing:
    def __init__(self, width, height, title):
        self.parts = [
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" '
            f'height="{height}" viewBox="0 0 {width} {height}">',
            f'<title>{escape(title)}</title>',
            '<rect width="100%" height="100%" fill="white"/>',
            '<g font-family="Arial,Helvetica,sans-serif">'
        ]

    def text(self, x, y, s, size, color=NAVY, bold=False, anchor="start", italic=False):
        self.parts.append(
            f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" '
            f'font-style="{"italic" if italic else "normal"}" '
            f'font-weight="{700 if bold else 400}" fill="{color}">{escape(str(s))}</text>')

    def box(self, x, y, w, h, color):
        self.parts.append(
            f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{color}"/>')

    def line(self, path, color, width):
        self.parts.append(f'<path d="{path}" fill="none" stroke="{color}" '
                          f'stroke-width="{width}" stroke-linecap="round"/>')

    def save(self, path):
        path.write_text("\n".join(self.parts)+"\n</g>\n</svg>\n", encoding="utf-8")
        ElementTree.parse(path)


class Axis:
    def __init__(self, records):
        self.seq = {}
        self.size = 0
        self.ticks = []
        for c, name, n in sorted(records, key=lambda x: chrom_key(x[0])):
            if n < 1 or name in self.seq:
                raise ValueError(f"Invalid or duplicate chromosome {name}")
            self.seq[name] = (self.size, n, c)
            self.size += n
        if not self.size:
            raise ValueError("Empty chromosome set")
        self.ticks = [SIDE*p/self.size for p, n, c in self.seq.values() if p]

    def interval(self, name, start, end):
        p, n, _ = self.seq[name]
        if not 1 <= start <= end <= n:
            raise ValueError(f"Block outside {name} ({start}, {end}, length {n})")
        return (p+start-1)*SIDE/self.size, (p+end)*SIDE/self.size


def load(folder):
    tips = list(read(folder/"panel.tsv"))
    meta = {t["code"]: t for t in tips}
    codes = list(meta)
    rank = {t: i for i, t in enumerate(codes)}
    if len(tips) != len(codes) or len(codes) != 12:
        raise ValueError("Expected twelve distinct taxa")
    seqs = {t: [] for t in codes}
    for r in read(folder/"chromosomes.tsv"):
        seqs[r["code"]].append((r["chromosome"], r["sequence"], int(r["length"])))
    axes = {t: Axis(v) for t, v in seqs.items()}
    pairs, paths = {}, defaultdict(list)
    for row in read(folder/"pairs.tsv"):
        a, b = sorted((row["a"], row["b"]), key=rank.get)
        if a == b or (a, b) in pairs:
            raise ValueError(f"Repeated pair {a} / {b}")
        pairs[a, b] = (int(row["anchors"]), int(row["blocks"]))
    expected = set(itertools.combinations(codes, 2))
    if set(pairs) != expected:
        raise ValueError(f"Missing or unexpected pairs {set(pairs) ^ expected}")
    for r in read(folder/"links.tsv"):
        a, b, strand = r["a"], r["b"], r["strand"]
        if a == b or strand not in ("+", "-"):
            raise ValueError(f"Invalid block {r}")
        ra = axes[a].interval(r["r"], int(r["rs"]), int(r["re"]))
        qb = axes[b].interval(r["q"], int(r["qs"]), int(r["qe"]))
        if rank[a] > rank[b]:
            a, b, ra, qb = b, a, qb, ra
        x, u = ra
        y, v = qb if strand == "+" else qb[::-1]
        paths[a, b, strand].append(f"M{x:.2f} {SIDE-y:.2f}L{u:.2f} {SIDE-v:.2f}")
    for (a, b), (anchors, blocks) in pairs.items():
        count = sum(len(paths[a, b, strand]) for strand in "+-")
        if count != blocks or anchors < 0:
            raise ValueError(f"{a} × {b} has {count} links and {blocks} reported blocks")
    return meta, axes, pairs, paths


def render(meta, axes, pairs, paths, out):
    codes = list(meta)
    edge = LEFT+len(codes)*CELL
    bottom = TOP+len(codes)*CELL
    hmin, hmax = (f(n for n, k in pairs.values()) for f in (min, max))
    low, high = math.log1p(hmin), math.log1p(hmax)
    title = f"Chromosome synteny across {len(codes)} primate genomes"
    g = Drawing(edge+43, bottom+155, title)
    g.text(45, 48, "GenoAstra", 30, TEAL, True)
    g.text(43, 112, title, 53, NAVY, True)
    g.text(edge-3, 109, f"{len(pairs)} direct comparisons", 30, GREY, False, "end")
    g.text(45, 172, "Lower triangle", 26, NAVY, True)
    g.text(45, 215, "Block orientation", 23, GREY)
    for x, y, label, c in [(303, -23, "Same", FORWARD), (516, 23, "Opposite", REVERSE)]:
        g.line(f"M{x} {206-y/2}l35 {y}", c, 5)
        g.text(x+50, 215, label, 24, c, True)
    g.text(895, 172, "Upper triangle", 26, NAVY, True)
    g.text(895, 215, "Shared 21-mers", 23, GREY)
    g.text(1127, 215, "Log scale", 22, GREY)
    x0, bar = 1340, edge-1400
    g.parts.append('<defs><linearGradient id="anchors">')
    for i in range(len(HEAT)):
        t = i/(len(HEAT)-1)
        g.parts.append(f'<stop offset="{t:.3f}" stop-color="{palette(t)}"/>')
    g.parts.append('</linearGradient></defs>')
    g.box(x0, 154, bar, 22, "url(#anchors)")
    for i in range(5):
        x = round(x0+bar*i/4, 2)
        value = math.expm1(low+(high-low)*i/4)
        g.text(x, 212, compact(value), 22, GREY, True, "middle")
    g.line(f"M45 244H{edge}", "#CCDADF", 1.5)
    g.text(46, 287, "Species", 24, GREY, True)
    for i, a in enumerate(codes):
        g.text(LEFT+CELL*i+CELL/2, 287, a, 25, NAVY, True, "middle")
    for i, b in enumerate(codes):
        y = TOP+i*CELL
        t = axes[b]
        name = meta[b]["species"].replace("_", " ")
        g.text(45, y+68, name, min(25, 329/(len(name)*.56)), NAVY, True, italic=True)
        g.text(45, y+104, f"{len(t.seq)} chr   ·   {t.size/1e9:.2f} Gb", 21, GREY)
        if i:
            g.line(f"M45 {y}H{LEFT-28}", "#DDE6EB", 1.3)
        for j, a in enumerate(codes):
            x = LEFT+j*CELL
            mid = x+CELL/2
            if i == j:
                g.box(x+2, y+2, CELL-4, CELL-4, NAVY)
                g.text(mid, y+85, a, 30, "#ffffff", True, "middle")
                continue
            key = (a, b) if i > j else (b, a)
            n, k = pairs[key]
            tip = f"{a} × {b} · {n:,} shared 21-mers · {k:,} blocks"
            g.parts.append(f'<g><title>{escape(tip)}</title>')
            if i < j:
                scale = (math.log1p(n)-low)/(high-low) if low != high else 0.5
                c = "#ffffff" if scale > .56 else "#092E42"
                g.box(x+2, y+2, CELL-4, CELL-4, palette(scale))
                number = compact(n)
                g.text(mid, y+71, number, min(29, 133/(len(number)*.6)), c, True, "middle")
                g.text(mid, y+101, f"{k:,} blocks", 18, c, False, "middle")
            else:
                g.box(x+2, y+2, CELL-4, CELL-4, "#F2F6F9")
                g.parts.append(f'<g transform="translate({x+PAD},{y+PAD})">')
                ticks = [f"M{p:.2f} {SIDE+1}v3" for p in axes[a].ticks]
                ticks += [f"M-4 {SIDE-p:.2f}h3" for p in t.ticks]
                g.line("".join(ticks), "#99ADB9", .8)
                for strand, color in (("+", FORWARD), ("-", REVERSE)):
                    segments = paths[a, b, strand]
                    for z in range(0, len(segments), 1500):
                        g.line("".join(segments[z:z+1500]), color, 2.3)
                g.parts.append("</g>")
            g.parts.append("</g>")
    g.line(f"M45 {bottom+22}H{edge}", "#CCDADF", 1.5)
    g.text(45, bottom+61, "Each plot spans the named chromosomes of both assemblies. Column coordinates increase to the right and row coordinates increase upward.", 23, NAVY)
    g.text(45, bottom+97, "Ticks mark chromosome boundaries. Each assembly retains its original chromosome orientations. Axes scale to the total length shown for each species.", 22, GREY)
    g.text(45, bottom+131, "Shading counts sampled 21-mers found once in each of the two chromosome sets. The smaller numbers count synteny blocks. M denotes one million.", 22, GREY)
    out.mkdir(parents=True, exist_ok=True)
    g.save(out/"matrix.svg")
    # Exact counts are symmetric. Diagonal cells identify taxa only.
    matrix = {(x, y): n for (a, b), (n, _) in pairs.items() for x, y in [(a, b), (b, a)]}
    write(out/"matrix.tsv", ["code", *codes],
          [[t, *[matrix.get((t, u), "") for u in codes]] for t in codes])
    write(out/"matrix_axes.tsv",
          "code sequence chromosome length cumulative_start1 cumulative_end1".split(),
          [[t, s, c, n, p+1, p+n] for t in codes for s, (p, n, c) in axes[t].seq.items()])
    print("PASS matrix", len(codes), "taxa", len(pairs), "pairs",
          sum(k for _, k in pairs.values()), "blocks", hmin, hmax, "anchor range")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--data", type=Path, default=Path("multi"))
    cli.add_argument("--out", type=Path, default=Path("figures"))
    args = cli.parse_args()
    render(*load(args.data), args.out)

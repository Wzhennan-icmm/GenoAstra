#!/usr/bin/env python3
"""Vector figures for the GenoAstra rice benchmark. The SVG path uses only the standard library.

Run python3 plot.py --tables tables --out figures [--pdf] [--loci N --sites N].
PDF output optionally uses ReportLab and is drawn directly from the same vector primitives.
"""
from __future__ import annotations

import argparse
import csv
import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from xml.sax.saxutils import escape

INK = "#122f43"
TEXT = "#36576c"
FAINT = "#d7e2e8"
TEAL = "#086e77"
RUST = "#b43d18"
W = 1750


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def num(x):
    return f"{x:.3f}".rstrip("0").rstrip(".")


class Board:
    """Coordinates are in viewBox units. PDF uses a top-left origin like SVG."""
    def __init__(self, folder, base, title, description, height, pdf):
        self.path = folder / base
        self.height = height
        self.svg = [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {height}" '
            f'width="{W}" height="{height}" role="img" aria-labelledby="title desc">',
            f'<title id="title">{escape(title)}</title><desc id="desc">{escape(description)}</desc>',
            '<g font-family="Arial, Helvetica, sans-serif">',
        ]
        self.pdf = None
        if pdf:
            from reportlab.pdfgen.canvas import Canvas
            from reportlab.lib.colors import HexColor
            self.color = HexColor
            self.pdf = Canvas(str(self.path.with_suffix(".pdf")), pagesize=(W, height),
                              invariant=1, pageCompression=1)
            self.pdf.setTitle(title)
            self.pdf.setAuthor("GenoAstra")
            self.pdf.setSubject(description)
        self.box(0, 0, W, height, "#ffffff")
        self.label(28, 43, title, 32, INK, bold=True)

    def save(self):
        self.svg.append("</g></svg>")
        self.path.with_suffix(".svg").write_bytes(("\n".join(self.svg) + "\n").encode("utf-8"))
        if self.pdf:
            self.pdf.showPage()
            self.pdf.save()

    def label(self, x, y, txt, size=18, color=TEXT, bold=False, anchor="start", italic=False):
        txt = str(txt)
        self.svg.append(f'<text x="{num(x)}" y="{num(y)}" font-size="{size}" fill="{color}" '
                        f'font-style="{"italic" if italic else "normal"}" text-anchor="{anchor}" '
                        f'font-weight="{700 if bold else 400}">{escape(txt)}</text>')
        if self.pdf:
            p = self.pdf
            p.setFillColor(self.color(color))
            face = ("Helvetica-BoldOblique" if italic and bold else "Helvetica-Oblique" if italic
                    else "Helvetica-Bold" if bold else "Helvetica")
            p.setFont(face, size)
            {"start": p.drawString, "middle": p.drawCentredString, "end": p.drawRightString}[anchor](
                x, self.height-y, txt)

    def box(self, x, y, w, h, fill, radius=0, tip=""):
        extra = f"<title>{escape(tip)}</title>" if tip else ""
        self.svg.append(f'<rect x="{num(x)}" y="{num(y)}" width="{num(w)}" height="{num(h)}" '
                        f'rx="{num(radius)}" fill="{fill}">{extra}</rect>')
        if self.pdf:
            self.pdf.setFillColor(self.color(fill))
            self.pdf.roundRect(x, self.height-y-h, w, h, radius, stroke=0, fill=1)

    def line(self, x1, y1, x2, y2, color=FAINT, width=1, dash=()):
        style = f' stroke-dasharray="{" ".join(map(str,dash))}"' if dash else ""
        self.svg.append(f'<path d="M{num(x1)} {num(y1)}L{num(x2)} {num(y2)}" fill="none" '
                        f'stroke="{color}" stroke-width="{width}"{style}/>')
        if self.pdf:
            p = self.pdf
            p.setStrokeColor(self.color(color))
            p.setLineWidth(width)
            p.setDash(list(dash))
            p.line(x1, self.height-y1, x2, self.height-y2)

    def dot(self, x, y, r, fill):
        self.svg.append(f'<circle cx="{num(x)}" cy="{num(y)}" r="{num(r)}" fill="{fill}"/>')
        if self.pdf:
            self.pdf.setFillColor(self.color(fill))
            self.pdf.circle(x, self.height-y, r, stroke=0, fill=1)

    def ribbon(self, a, b, c, d, top, bottom, color, alpha, edge, tip):
        # a,b are the upper interval. c,d are reversed for minus-strand blocks.
        m1 = top + (bottom-top)*0.46
        m2 = bottom - (bottom-top)*0.46
        fmt = lambda *pts: " ".join(num(p) for p in pts)
        path = (f'M{fmt(a,top)}L{fmt(b,top)}C{fmt(b,m1,d,m2,d,bottom)}'
                f'L{fmt(c,bottom)}C{fmt(c,m2,a,m1,a,top)}Z')
        self.svg.append(f'<path d="{path}" fill="{color}" fill-opacity="{alpha}" '
                        f'stroke="{color}" stroke-width="{edge}" stroke-opacity="0.84">'
                        f'<title>{escape(tip)}</title></path>')
        if self.pdf:
            p = self.pdf
            h = self.height
            p.saveState()
            p.setLineWidth(edge)
            p.setFillColor(self.color(color))
            p.setFillAlpha(alpha)
            p.setStrokeColor(self.color(color))
            p.setStrokeAlpha(0.84)
            p.setDash([])
            obj = p.beginPath()
            obj.moveTo(a, h-top)
            obj.lineTo(b, h-top)
            obj.curveTo(b, h-m1, d, h-m2, d, h-bottom)
            obj.lineTo(c, h-bottom)
            obj.curveTo(c, h-m2, a, h-m1, a, h-top)
            obj.close()
            p.drawPath(obj, stroke=1, fill=1)
            p.restoreState()


def chr_no(name):
    # Only the numeric nuclear chromosomes are expected in the published tables.
    m = re.fullmatch(r"(?:chr(?:omosome)?[_.-]?)?0*([1-9][0-9]*)", name, flags=re.I)
    require(m, f"Expected numeric chromosome label, found {name}")
    return int(m.group(1))


@dataclass(frozen=True)
class Block:
    i: int
    lo: int
    hi: int
    j: int
    left: int
    right: int
    sign: str
    count: int
    aligned: int
    identity: float


def read_blocks(path, order, sizes):
    pairs = set(zip(order, order[1:]))
    blocks = defaultdict(list)
    with path.open(encoding="utf-8-sig", newline="") as f:
        for n, r in enumerate(csv.reader(f, delimiter="\t"), start=1):
            if not r or r[0].startswith("#") or (n == 1 and r[0] not in order):
                continue
            require(len(r) == 12, f"Expected twelve columns in {path} line {n}")
            a, b, c, x, y, d, u, v, sign, count, al, pct = r
            if (b, a) in pairs:
                # Keep the original sign when exchanging the reference and query.
                a, b, c, x, y, d, u, v = b, a, d, u, v, c, x, y
            if (a, b) not in pairs:
                continue
            z = Block(chr_no(c), int(x), int(y), chr_no(d), int(u), int(v), sign,
                      int(count), int(al), float(pct))
            require(1 <= z.lo <= z.hi <= sizes[a][z.i] and 1 <= z.left <= z.right <= sizes[b][z.j]
                    and sign in "+-" and z.aligned > 0 and z.count > 0 and 0 <= z.identity <= 100,
                    f"Invalid block in {path} line {n}")
            blocks[a, b].append(z)
    require(set(blocks) == pairs, f"Missing adjacent pairs: {pairs-set(blocks)}")
    return blocks


def synteny(tables, folder, names, args):
    sizes = defaultdict(dict)
    for r in rows(tables / "chromosomes.tsv"):
        s, c, length = r["assembly"], chr_no(r["chromosome"]), int(r["length"])
        require(c not in sizes[s] and length > 0, f"Duplicate or invalid length {s} {c}")
        sizes[s][c] = length
    order = list(names)
    chroms = sorted(sizes[order[0]])
    require(set(names) == set(sizes), "Sequence assemblies must match the taxon table")
    require(all(sorted(sizes[s]) == chroms for s in names), "Inconsistent chromosome numbering")
    blocks = read_blocks(tables / "blocks.tsv", order, sizes)
    counts = {}
    if (tables / "counts.tsv").exists():
        for r in rows(tables / "counts.tsv"):
            a, b, total = r["assembly_a"], r["assembly_b"], int(r["total_blocks"])
            if (b, a) in blocks:
                a, b = b, a
            if (a, b) in blocks:
                counts[a, b] = total
        require(counts.keys() == blocks.keys(), "Incomplete block counts")
        require(all(len(bl) <= counts[k] for k, bl in blocks.items()), "More blocks plotted than detected")
    if args.min_aligned:
        counts = {k:len(v) for k,v in blocks.items()}
        blocks = {k:[r for r in v if r.aligned >= args.min_aligned] for k,v in blocks.items()}
        require(all(blocks.values()),"Display threshold excludes all blocks from at least one pair")
    total = sum(map(len, blocks.values()))
    rev = sum(r.sign == "-" for bl in blocks.values() for r in bl)
    x0, x1, gap = 285, 1514, 13
    starts = {}
    cols = {c: max(sizes[s][c] for s in names) for c in chroms}
    scale = (x1-x0-(len(chroms)-1)*gap) / sum(cols.values())
    pos = x0
    for c in chroms:
        starts[c] = pos
        pos += scale*cols[c] + gap

    def coord(s, c, offset=0):
        return starts[c] + scale*((cols[c]-sizes[s][c])/2 + offset)

    y0, step, thickness = 159, 105, 14
    last = y0 + (len(names)-1)*step
    title = "Chromosome synteny across Oryzeae"
    info = (f"{total:,} displayed synteny blocks from {len(blocks)} adjacent comparisons. "
            f"{rev:,} are in reverse orientation. Chromosomes are centered by number at a common base-pair scale.")
    b = Board(folder, "synteny", title, info, last+103, args.pdf)
    b.label(W-28, 41, f"{len(blocks)} pairwise comparisons   /   {total:,} blocks shown", 21, TEAL, True, "end")
    palette = {(False, False): "#278ba0", (False, True): "#e6652b",
               (True, False): "#7451a1", (True, True): "#ae2858"}
    groups = [
        (28, (False, False), "Same chromosome number, forward"),
        (427, (False, True), "Same number, reverse"),
        (736, (True, False), "Different numbers, forward"),
        (1094, (True, True), "Different numbers, reverse"),
    ]
    for gx, group, label in groups:
        b.box(gx, 68, 25, 12, palette[group], 2)
        b.label(gx+35, 80, label, 18)
    scale_end = W-28
    bar = 20_000_000 * scale
    b.label(scale_end-bar-12, 80, "20 Mb", 18, INK, True, "end")
    b.line(scale_end-bar, 74, scale_end, 74, INK, 2.5)
    for x in (scale_end-bar, scale_end):
        b.line(x, 68, x, 80, INK, 2.5)
    b.line(28, 98, W-28, 98, FAINT, 1.5)
    b.label(28, 125, "Species", 19, INK, True)
    b.label(1615, 125, "Shown / total" if counts else "Shown", 17, INK, True, "end")
    b.label(1722, 125, "Reverse", 17, INK, True, "end")
    for i, c in enumerate(chroms):
        x, w = starts[c], cols[c]*scale
        if i % 2 == 0:
            b.box(x-gap/2, 134, w+gap, last-112, "#f4f8fa", 3)
        b.label(x+w/2, 125, str(c), 18, INK, True, "middle")
    for i, (s, t) in enumerate(zip(order, order[1:])):
        y = y0+i*step
        bl = blocks[s, t]
        nrev = sum(z.sign == "-" for z in bl)
        shown = f"{len(bl):,} / {counts[s,t]:,}" if counts else f"{len(bl):,}"
        b.label(1615, y+step/2+7, shown, 19, INK, False, "end")
        b.label(1722, y+step/2+7, f"{nrev:,}", 19, RUST if nrev else TEXT, True, "end")
        for z in sorted(bl, key=lambda r: (r.i != r.j, r.sign == "-", -r.aligned)):
            low, high = coord(s, z.i, z.lo-1), coord(s, z.i, z.hi)
            left, right = coord(t, z.j, z.left-1), coord(t, z.j, z.right)
            cross, reverse = z.i != z.j, z.sign == "-"
            if reverse:
                left, right = right, left
            tip = (f"{s} chr{z.i} {z.lo:,}–{z.hi:,} | {t} chr{z.j} {z.left:,}–{z.right:,} ({z.sign})"
                   f" | {z.count:,} alignments | {z.aligned:,} bp | {z.identity:.2f}% identity")
            b.ribbon(low, high, left, right, y+thickness/2-0.4, y+step-thickness/2+0.4,
                     palette[cross, reverse], 0.55 if reverse else 0.33 if cross else 0.42,
                     0.75 if reverse or cross else 0.36, tip)
    for i, s in enumerate(order):
        y = y0+i*step
        mb = sum(sizes[s].values()) / 1e6
        b.label(28, y-2, names[s], 22, INK, italic=True)
        b.label(28, y+22, f"{s}   /   {mb:.1f} Mb", 17, TEXT)
        for c in chroms:
            x, length = coord(s, c), sizes[s][c]
            b.box(x, y-thickness/2, scale*length, thickness, "#194b63", 3,
                  f"{s} chr{c} | {length:,} bp")
    b.line(28, last+40, W-28, last+40, FAINT, 1.5)
    note = f"Displayed blocks have at least {args.min_aligned:,} aligned reference bases (summed lengths). " if args.min_aligned else "All detected blocks are shown. "
    b.label(28, last+68, note + "Ribbons can span unaligned gaps.", 18)
    b.label(W-28, last+68, f"{rev:,} reverse blocks shown", 18, RUST, True, "end")
    b.label(28, last+91, "Lengths are drawn at the same scale in every row. Reverse orientation alone does not establish an inversion.", 17)
    b.save()
    print(f"Synteny: {len(chroms)} chromosomes × {len(names)} species, {total} drawn, {rev} reverse")


def rooted_tree(text, outgroup, order):
    """Parse simple IQ-TREE Newick and orient its split-labelled edges on the outgroup.

    The outgroup branch is bisected for display. Neither split support nor total
    patristic length changes. The input may be multifurcating at the root.
    """
    tokens = iter(re.findall(r"[^():,;\s]+|[():,;]", text))
    t = next(tokens, "")
    adjacency, tips = defaultdict(dict), []

    def consume(expected=None):
        nonlocal t
        require(t and (expected is None or t == expected), f"Malformed Newick near {t!r}")
        ret = t
        t = next(tokens, "")
        return ret

    def attach(a, b, length, support):
        adjacency[a][b] = adjacency[b][a] = (length, support)

    idx = 0

    def walk():
        nonlocal idx
        support = None
        if t == "(":
            consume("(")
            idx += 1
            node = idx
            while True:
                child, length, sup = walk()
                attach(node, child, length, sup)
                if t != ",":
                    break
                consume(",")
            consume(")")
            if t and t not in ":,);":
                support = float(consume().split("/")[-1])
                require(0 <= support <= 100, "UFBoot support outside the range 0–100")
        else:
            node = consume().strip("'")
            tips.append(node)
        length = None
        if t == ":":
            consume(":")
            length = float(consume())
            require(math.isfinite(length) and length >= 0, "Invalid distance")
        return node, length, support

    top, _, _ = walk()
    consume(";")
    require(not t and Counter(tips) == Counter(order), "Tree tip names differ from the species table")
    require(outgroup in tips and len(tips) >= 3, "An explicit outgroup and at least three taxa are needed")
    if len(adjacency[top]) == 2:
        (a, (al, au)), (b, (bl, bu)) = adjacency.pop(top).items()
        del adjacency[a][top], adjacency[b][top]
        require(au is None or bu is None or au == bu, "Conflicting supports on opposite sides of a split")
        attach(a, b, al+bl if al is not None and bl is not None else None, au if au is not None else bu)
    tip, = adjacency[outgroup]
    length, _ = adjacency[outgroup].pop(tip)
    del adjacency[tip][outgroup]
    half = length/2 if length is not None else None
    attach(0, tip, half, None)
    attach(0, outgroup, half, None)
    child, support, height, depth, first = {}, {}, {}, {0: 0.0}, {}
    ranked = {name: n for n, name in enumerate(order)}
    leaves = []

    def orient(node, parent):
        child[node] = [z for z in adjacency[node] if z != parent]
        if not child[node]:
            require(node in ranked, "Tree has an unlabeled tip")
            height[node], first[node] = 0, ranked[node]
            return
        for z in child[node]:
            length, sup = adjacency[node][z]
            depth[z] = depth[node]+length if length is not None and depth[node] is not None else None
            if sup is not None and node != 0:
                support[z] = sup
            orient(z, node)
        first[node] = min(first[z] for z in child[node])
        height[node] = max(height[z] for z in child[node])+1
        child[node].sort(key=lambda z: (z == outgroup, first[z]))

    def emit(node):
        if not child[node]:
            leaves.append(node)
        for z in child[node]:
            emit(z)

    orient(0, None)
    emit(0)
    require(len(leaves) == len(order), "Incorrect leaf count")
    return leaves, child, height, support, depth


def tree(tables, folder, names, args, phylogram=False):
    inp = (tables / "tree.nwk").read_text(encoding="utf-8-sig").strip()
    order, children, height, support, depth = rooted_tree(inp, args.outgroup, list(names))
    data = {}
    for r in rows(tables / "summary.tsv"):
        s = r["assembly"]
        if s == args.ref:
            continue
        require(s not in data, f"Multiple reference comparisons for {s}")
        cov, pct = float(r["ref_coverage_pct"]), float(r["identity_pct"])
        require(0 <= cov <= 100 and 0 <= pct <= 100, f"Invalid statistics for {s}")
        data[s] = (cov, pct)
    require(data.keys() == set(order)-{args.ref}, "Each non-reference assembly needs one pair of statistics")
    dx, dy, row = 30, 187, 68
    tx, tx2 = dx+8, 603
    last = dy+row*(len(order)-1)
    if phylogram:
        require(None not in depth.values() and max(depth.values()) > 0,
                "Phylogram requires branch lengths")
        step = (tx2-tx) / max(depth.values())
        x = {k: tx+step*v for k, v in depth.items()}
    else:
        step = (tx2-tx) / height[0]
        x = {k: tx2-step*v for k, v in height.items()}
    y = {s: dy+row*j for j, s in enumerate(order)}

    def ordinate(node):
        if children[node]:
            yy = [ordinate(z) for z in children[node]]
            y[node] = (yy[0]+yy[-1])/2
        return y[node]

    ordinate(0)
    title = "Phylogenetic relationships across Oryzeae"
    desc = ("Concatenated maximum likelihood tree rooted for display on " + names[args.outgroup] +
            ". Per-species measurements come from separate pairwise whole-genome alignments to " +
            names[args.ref] + ". Original Newick: " + inp)
    base = "phylogram" if phylogram else "tree"
    b = Board(folder, base, title, desc, last+141, args.pdf)
    b.label(W-28, 41, f"{len(order)} species   /   IQ-TREE 2", 21, TEAL, True, "end")
    meta = ["Maximum likelihood"]
    if args.loci:
        meta.append(f"{args.loci:,} loci")
    if args.sites:
        meta.append(f"{args.sites:,} aligned sites")
    if args.model:
        meta.append(args.model)
    if args.bootstrap:
        meta.append(f"{args.bootstrap:,} ultrafast bootstrap replicates")
    b.label(28, 77, "   /   ".join(meta), 19)
    b.line(28, 98, W-28, 98, FAINT, 1.4)
    b.label(28, 132, "Branch lengths" if phylogram else "Topology and UFBoot (%)", 19, INK, True)
    b.label(632, 132, "Species", 19, INK, True)
    b.label(902, 132, "Assembly", 19, INK, True)
    cx, cw, ix, iw = 1045, 223, 1412, 214
    b.label(cx, 126, "Reference coverage (%)", 19, INK, True)
    b.label(ix, 126, "Alignment identity (%)", 19, INK, True)
    for i, s in enumerate(order):
        if i % 2 == 0:
            b.box(17, y[s]-row/2+4, W-34, row-3, "#f5f8fa", 3)
    lo = max(0, min(90, 10 * math.floor(min(v[1] for v in data.values())/10)))
    for pos, width, baseval, count in [(cx, cw, 0, 4), (ix, iw, lo, 2)]:
        for j in range(count+1):
            xx = pos+width*j/count
            b.label(xx, 149, num(baseval+(100-baseval)*j/count), 15, TEXT, anchor="middle")
            b.line(xx, 157, xx, last+29, "#d8e4e8", 1)
    for s in order:
        v = y[s]
        if tx2 - x[s] > 3:
            b.line(x[s], v, tx2+9, v, "#acbec8", 1.1, (4, 4))
        b.label(632, v+7, names[s], 22, INK, italic=True)
        b.label(902, v+7, s, 19, TEAL if s == args.ref else TEXT, s == args.ref)
        if s == args.ref:
            b.box(cx-6, v-19, W-cx-20, 38, "#eef5f5", 5)
            b.label((cx+W-28)/2, v+6, "Reference genome", 18, TEAL, True, "middle")
            continue
        cov, pct = data[s]
        b.box(cx, v-7, cw, 14, "#e1eaef", 3)
        b.box(cx, v-7, cw*cov/100, 14, TEAL, 3, f"{s} | {cov:.3f}% of {names[args.ref]}")
        b.label(1356, v+7, f"{cov:.2f}", 20, INK, True, "end")
        b.line(ix, v, ix+iw, v, "#cfdae2", 2)
        b.dot(ix+iw*(pct-lo)/(100-lo), v, 7.5, "#b44e1d")
        b.label(1717, v+7, f"{pct:.2f}", 20, INK, True, "end")
    for k, kids in children.items():
        if kids:
            b.line(x[k], y[kids[0]], x[k], y[kids[-1]], INK, 2.7)
        for z in kids:
            b.line(x[k], y[z], x[z], y[z], INK, 2.7)
            if not phylogram and z in support:
                # Support pertains to an edge, not the root inserted for display.
                values = num(support[z])
                bx = (x[k]+x[z])/2
                span = 9.7 * len(values)+9
                b.box(bx-span/2, y[z]-12, span, 24, "#ffffff", 4)
                b.label(bx, y[z]+6, values, 17, TEAL if support[z] >= 95 else RUST, True, "middle")
    b.line(28, last+45, W-28, last+45, FAINT, 1.4)
    b.label(28, last+78, f"Rooted on {names[args.outgroup]}", 18, INK, True)
    if phylogram:
        m = 174 / step
        e = 10**math.floor(math.log10(m))
        unit = max(k*e for k in (1, 2, 5) if k*e <= m)
        b.line(28, last+111, 28+unit*step, last+111, INK, 2.5)
        for tx0 in (28, 28+unit*step):
            b.line(tx0, last+105, tx0, last+117, INK, 2.5)
        b.label(42+unit*step, last+117, f"{unit:g} substitutions per site", 18)
    else:
        b.label(28, last+112, "Horizontal branch lengths are schematic.", 18)
    b.label(633, last+78, f"Genome alignments to {names[args.ref]} ({args.ref})", 18, INK, True)
    b.label(633, last+112, "Coverage counts each aligned reference base once. Identity is weighted by aligned reference length.", 18)
    b.save()
    print(f"{base}: {len(order)} taxa, {len(support)} supported splits, displayed outgroup {order[-1]}")


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, default=here/"tables")
    parser.add_argument("--out", type=Path, default=here)
    parser.add_argument("--pdf", action="store_true", help="Also generate vector PDF with ReportLab")
    parser.add_argument("--only", choices=["synteny", "tree"])
    parser.add_argument("--ref", default="Osat")
    parser.add_argument("--outgroup", default="Lper")
    parser.add_argument("--loci", type=int)
    parser.add_argument("--sites", type=int)
    parser.add_argument("--model")
    parser.add_argument("--min-aligned", type=int, default=0, help="Minimum sum of aligned reference lengths per illustrated block")
    parser.add_argument("--bootstrap", type=int, default=1000)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    raw = rows(args.tables/"assemblies.tsv")
    names = {r["assembly"]: r["species"].replace("_", " ") for r in raw}
    require(len(names) == len(raw) and len(set(names.values())) == len(raw), "Duplicate genome or species")
    require(args.ref in names and args.outgroup in names, "Reference or outgroup is missing")
    if args.only != "tree":
        synteny(args.tables, args.out, names, args)
    if args.only != "synteny":
        tree(args.tables, args.out, names, args)
        tree(args.tables, args.out, names, args, phylogram=True)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""A phylogeny-guided, multi-genome GenoAstra plot from shared block intervals.

Run at the repository root. The three input tables are panel.tsv (code,
species, accession), chromosomes.tsv (code, sequence, chromosome, length) and
segments.tsv (block, code, seq, start, end, strand, anchors). Segments are
1-based inclusive with a shared orientation within each block.
"""
import argparse
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path
from types import SimpleNamespace
from xml.etree import ElementTree as ET

sys.path.insert(0, str(Path("scripts").resolve()))
import mumsyn as ga

# Consecutive chromosomes differ in lightness and hue. The numerical legend and
# accession-resolved display table remain available if colors are ambiguous.
COLORS = ("#14699B", "#E3753B", "#00876C", "#9864B3", "#DA5062", "#36A2B8",
          "#D29A25", "#4660A5", "#C74785", "#5B933E", "#A56545", "#407994",
          "#EF9971", "#714FA0", "#199788", "#B53C57", "#8ABA4B", "#A676BC",
          "#0A7F97", "#D2728B", "#C6851D", "#597BBC", "#133F56", "#894B61")
NAMES = {
    "Hsap": "Human", "Ptro": "Chimpanzee", "Pabe": "Sumatran orangutan",
    "Nleu": "Northern white-cheeked gibbon", "Mmul": "Rhesus macaque",
    "Panu": "Olive baboon", "Rrox": "Golden snub-nosed monkey",
    "Sbol": "Bolivian squirrel monkey", "Cjac": "Common marmoset",
    "Pcup": "Coppery titi monkey", "Lcat": "Ring-tailed lemur",
    "Mmur": "Gray mouse lemur",
}
NAVY, SLATE, TEAL = "#102F46", "#405F72", "#047668"
PALE, LINE, BRANCH = "#DFE9EE", "#C6D6DE", "#67899C"
WIDTH, LEFT, RIGHT, GAP = 2700, 511, 41, 11
AREA, TOP, PITCH = WIDTH-LEFT-RIGHT, 248, 160

def records(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def table(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(rows)


def chrom_rank(chrom):
    # Natural order for 1, 2A, 2B, 3, ... X, Y. Keep label as supplied.
    return [int(x) if i % 2 else x.upper() for i, x in enumerate(re.split(r"(\d+)", chrom))]


def pruned_tree(path, meta, display_clade=None):
    """Prune the tree and put the display root on the requested bipartition."""
    source = path.read_text().strip()
    root = ga.parse_newick(source)
    names = {v["species"].replace(" ", "_"): k for k, v in meta.items()}
    graph, labels = defaultdict(list), {}
    for n in ga.tree_nodes(root):
        if n.parent:
            graph[n].append(n.parent)
            graph[n.parent].append(n)
        if not n.children:
            name = n.name.replace(" ", "_")
            if name in names or name in meta:
                labels[n] = names.get(name, name)
    if set(labels.values()) != set(meta) or len(labels) != len(meta):
        raise ValueError("Check tree tips against the drawing panel")
    rank = {code: i for i, code in enumerate(meta)}

    def oriented(n, parent):
        if n in labels:
            code = labels[n]
            return SimpleNamespace(kids=[], keys=[code], depth=0, rank=rank[code])
        children = [t for m in graph[n] if m != parent and (t := oriented(m, n))]
        if not children:
            return None
        if len(children) == 1:
            return children[0]
        return join(children)

    def join(children):
        children.sort(key=lambda t: t.rank)
        return SimpleNamespace(kids=children, keys=sum((t.keys for t in children), []),
                               depth=1+max(t.depth for t in children), rank=children[0].rank)

    outgroup = set(display_clade) if display_clade else set(meta).intersection({"Lcat", "Mmur", "Cmed", "Vrub", "Eruf"})
    if not outgroup:
        raise ValueError("Expected a strepsirrhine for display")
    for n in graph:
        for m in graph[n]:
            a = oriented(n, m)
            if a and set(a.keys) == outgroup:
                t = join([oriented(m, n), a])
                if t.keys[0] != next(iter(meta)):
                    raise ValueError("The color reference must be first in panel.tsv")
                return t
    raise ValueError("The selected tips do not contain the requested split")


def newick(t):
    return "(" + ",".join(newick(c) for c in t.kids) + ")" if t.kids else t.keys[0]


def track(code, data):
    seqs = sorted(data[code].items(), key=lambda x: chrom_rank(x[1][0]))
    return ga.Track(dict(name=code, seqs=[(s, v[1]) for s, v in seqs]), [s for s, _ in seqs])


def rect(svg, x, y, w, h, color, tip="", radius=0, extra=""):
    if w <= 0:
        return
    body = f"<title>{ga.esc(tip)}</title>" if tip else ""
    svg.add(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
            f'rx="{radius}" fill="{color}" {extra}>{body}</rect>')


def pathline(svg, d, color=LINE, width=1.6):
    svg.add(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}" stroke-linejoin="round"/>')


def text(svg, x, y, s, size, color=NAVY, bold=False, anchor="start", italic=False):
    svg.text(x, y, s, size=size, anchor=anchor, color=color,
             weight="bold" if bold else "normal", extra=' font-style="italic"' if italic else "")


def render_tree(svg, tree, y):
    def draw(node):
        x = round(146 - 105 * node.depth / tree.depth, 2)
        if not node.kids:
            return x, y[node.keys[0]]
        children = [draw(k) for k in node.kids]
        top, bot = children[0][1], children[-1][1]
        pathline(svg, f"M{x},{top} V{bot}", BRANCH, 2.5)
        for xx, yy in children:
            pathline(svg, f"M{x},{yy} H{xx}", BRANCH, 2.5)
        return x, (top+bot)/2
    draw(tree)
    for code, yy in y.items():
        c = TEAL if code == tree.keys[0] else NAVY
        svg.add(f'<circle cx="146" cy="{yy}" r="5" fill="{c}"/>')


def read_inputs(wd, min_span, names=NAMES):
    panel = list(records(wd/"panel.tsv"))
    meta = {r["code"]: r for r in panel}
    if len(panel) != len(meta) or len(meta) < 2 or set(meta) != set(names):
        raise ValueError("Expected distinct assembly codes matching the supplied names")
    data = {k: {} for k in meta}
    for row in records(wd/"chromosomes.tsv"):
        code, seq, label = row["code"], row["sequence"], row["chromosome"]
        length = int(row["length"])
        if not seq or not label or length < 1 or seq in data[code]:
            raise ValueError(f"Invalid chromosome {row}")
        data[code][seq] = label, length
    if any(not d or len({x[0] for x in d.values()}) != len(d) for d in data.values()):
        raise ValueError("Missing or duplicated chromosome labels")
    blocks = defaultdict(dict)
    for r in records(wd/"segments.tsv"):
        block, code, seq = r["block"], r["code"], r["seq"]
        s, e, n = int(r["start"]), int(r["end"]), int(r["anchors"])
        if (not block or code in blocks[block] or n < 1 or r["strand"] not in ("+", "-")
                or not 1 <= s <= e <= data[code][seq][1]):
            raise ValueError(f"Invalid or duplicated block segment {r}")
        blocks[block][code] = SimpleNamespace(seq=seq, s=s, e=e, size=e-s+1, strand=r["strand"], n=n)
    for k, group in blocks.items():
        if set(group) != set(meta):
            raise ValueError(f"Incomplete multi-genome block {k}")
    visible = {k: g for k, g in blocks.items() if min(v.size for v in g.values()) >= min_span}
    if not visible:
        raise ValueError("No complete blocks pass the display cutoff")
    return meta, data, visible, len(blocks)


def arrange(data, order, blocks):
    tracks = [track(code, data) for code in order]
    pairs = {}
    for u, v in zip(order, order[1:]):
        edges = []
        for g in blocks.values():
            x, y = g[u], g[v]
            edges.append(dict(r=x.seq, rs=x.s, re=x.e, q=y.seq, qs=y.s, qe=y.e,
                              strand="+" if x.strand == y.strand else "-",
                              aligned=min(x.size, y.size)))
        pairs[u+"__"+v] = dict(blocks=edges)
    ga.auto_orient_order(tracks, pairs, SimpleNamespace(reorder="auto", orient="auto"))
    scale = min((AREA-GAP*(len(t.chroms)-1))/t.total() for t in tracks)
    for t in tracks:
        # Centre the genome on the shared physical scale.
        start = LEFT+(AREA-scale*t.total()-GAP*(len(t.chroms)-1))/2
        t.layout(start, AREA, GAP, scale)
        assert start >= LEFT-0.001 and t.x_right <= WIDTH-RIGHT+0.001
    return tracks, ga.chrom_colors(tracks[0], COLORS), scale


def union_length(intervals):
    n = end = 0
    for a, b in sorted(intervals):
        n += max(0, b-max(a-1, end))
        end = max(end, b)
    return n


def ribbon(svg, tracks, ys, group, block, colour, labels, i, names=NAMES):
    # One vector path per shared block. A change of strand swaps its sides.
    coords, output = [], []
    for t in tracks:
        g = group[t.name]
        x, z = t.x(g.seq, g.s-1), t.x(g.seq, g.e)
        if g.strand == "-":
            x, z = z, x
        y = ys[t.name]
        coords.append((x, z, y))
        output.append([i, block, t.name, g.seq, labels[t.name][g.seq][0],
                       g.s, g.e, g.strand, g.n, colour, round(x, 3), round(z, 3)])
    # Each side follows a common block endpoint from track to track.
    def side(points):
        x, y = points[0]
        d = [f"{x:.3f},{y}"]
        for x2, y2 in points[1:]:
            sign = 1 if y2 > y else -1
            mid = (y+y2)//2
            d.append(f"L{x:.3f},{y+sign*20} C{x:.3f},{mid} {x2:.3f},{mid} {x2:.3f},{y2-sign*20} L{x2:.3f},{y2}")
            x, y = x2, y2
        return " ".join(d)
    a = side([(x, y) for x, z, y in coords])
    b = side([(z, y) for x, z, y in reversed(coords)])
    reference = tracks[0].name
    h = group[reference]
    tip = f"{block} · {names[reference]} chromosome {labels[reference][h.seq][0]} · {h.s:,}–{h.e:,} · {len(coords)} genomes"
    svg.add(f'<path id="block-{i}" d="M{a} L{b} Z" fill="{colour}" fill-opacity=".68" fill-rule="evenodd">'
            f'<title>{ga.esc(tip)}</title></path>')
    return output


def track_labels(svg, t, data, y, palette, reference="Hsap"):
    # Text occupies an independent white lane. Very short chromosomes get
    # staggered labels and small leader lines, never enlarged intervals.
    rect(svg, LEFT-12, y-13, AREA+24, 26, "#FFFFFF")
    ends = [-1e6]*3
    for seq in t.chroms:
        c, n = data[t.name][seq]
        x, w = t.x0[seq], n*t.scale
        name = c+("′" if seq in t.flip else "")
        tip = f"{t.name} {name} · {seq} · {n:,} bp"
        if t.name == reference:
            rect(svg, x, y-33, w, 17, palette[seq], tip, 2)
        rect(svg, x, y-12, w, 24, PALE, tip, 1.5)
        cx = x+w/2
        size = 17 if w >= 20 else 15
        half = .33*size*len(c) + (3 if seq in t.flip else 0)
        if c.startswith("LG") and len(c)>=4:
            half += 6
        row = next((k for k, right in enumerate(ends) if cx-half >= right+2), None)
        if row is None:
            raise ValueError(f"Label collision {t.name} {name}")
        ends[row] = cx+half
        shift = [0, 27, -27][row]
        if shift:
            dy = 1 if shift > 0 else -1
            pathline(svg, f"M{cx:.1f},{y+dy*5} v{dy*14}", BRANCH, 1)
            rect(svg, cx-half-1, y+shift-10, 2*half+2, 20, "#FFFFFF", radius=2)
        text(svg, cx, y+shift+6, name, size, NAVY, True, "middle")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--tree", type=Path, default=Path("examples/primates/validation/results/data/all/tree.nwk"))
    p.add_argument("--min-span", type=int, default=1, help="Minimum displayed interval length in every genome, in bp")
    p.add_argument("--names", type=Path, help="TSV with code and common_name columns, defaults to the Case 2 panel")
    p.add_argument("--display-clade", nargs="+", help="Codes on one side of the root split used for display")
    p.add_argument("--title", help="Optional title for the chromosome panel")
    args = p.parse_args()
    if args.min_span < 1:
        p.error("--min-span must be a positive integer")
    names = {r["code"]: r["common_name"] for r in records(args.names)} if args.names else NAMES
    meta, data, blocks, total = read_inputs(args.data, args.min_span, names)
    tree = pruned_tree(args.tree, meta, args.display_clade)
    reference = tree.keys[0]
    tracks, palette, scale = arrange(data, tree.keys, blocks)
    ys = {code: TOP+i*PITCH for i, code in enumerate(tree.keys)}
    footer = max(ys.values())+80
    args.out.mkdir(parents=True, exist_ok=True)
    title = args.title or f"Chromosome synteny across {len(tracks)} primate genomes"
    svg = ga.SVG(WIDTH, footer+137, title)
    rect(svg, 0, 0, WIDTH, svg.h, "#FFFFFF")
    text(svg, 44, 52, "GenoAstra", 32, TEAL, True)
    text(svg, 41, 118, title, 56, NAVY, True)
    shown = f"All {total:,}" if len(blocks) == total else f"{len(blocks):,} of {total:,}"
    text(svg, 44, 167, f"{shown} blocks shown. Each ribbon traces one block through all {len(tracks)} genomes. Color identifies the {names[reference].lower()} chromosome.", 27, SLATE)
    x = WIDTH-RIGHT
    ruler = 500000000*scale
    pathline(svg, f"M{x-ruler:.2f},90 v14 H{x} v-14", NAVY, 3)
    for i in range(1,5):
        pathline(svg, f"M{x-i*ruler/5:.2f},97 V104", NAVY, 2)
    text(svg, x-ruler/2, 79, "500 Mb", 25, NAVY, True, "middle")
    ordered = sorted(blocks, key=lambda k: (-sum(v.size for v in blocks[k].values()), k))
    displayed = []
    svg.add('<g id="shared-blocks">')
    for i, key in enumerate(ordered, 1):
        g = blocks[key]
        col = palette[g[reference].seq]
        displayed.extend(ribbon(svg, tracks, ys, g, key, col, data, i, names))
    svg.add("</g>")
    summary, layout = [], []
    for t in tracks:
        code = t.name
        y = ys[code]
        by_chr = defaultdict(list)
        for group in blocks.values():
            seg = group[code]
            by_chr[seg.seq].append((seg.s, seg.e))
        span = sum(union_length(a) for a in by_chr.values())
        rate = 100*span/t.total()
        assert 0 < rate <= 100
        summary.append([code, meta[code]["species"], meta[code]["accession"], len(t.chroms),
                        len(by_chr), t.total(), total, len(blocks), args.min_span, span, round(rate, 5)])
        for i, seq in enumerate(t.chroms, 1):
            layout.append([code, i, seq, data[code][seq][0], t.lens[seq],
                           int(seq in t.flip), round(t.x0[seq], 4), round(t.lens[seq]*scale, 4), y])
        species = meta[code]["species"].replace("_", " ")
        # Leave space before the first ribbon for particularly long genus names.
        width = 287 if args.names and len(species) >= 23 else 323
        text(svg, 170, y-17, species, min(26, width/(0.6*len(species))), NAVY, True, italic=True)
        text(svg, 170, y+15, names[code], min(22, 323/(0.58*len(names[code]))), SLATE)
        text(svg, 170, y+48, f"{span/1e6:,.1f} Mb  ·  {rate:.1f}%", 20, TEAL, True)
        track_labels(svg, t, data, y, palette, reference)
    render_tree(svg, tree, ys)
    pathline(svg, f"M42,{footer-19} H{WIDTH-RIGHT}", LINE, 2)
    text(svg, 44, footer+21, "Each track shows one genome at the same physical scale. Chromosome labels follow the assembly. A prime (′) marks a chromosome reversed for display.", 24, NAVY)
    text(svg, 44, footer+64, "Values beside the tree give the union of displayed block spans and its share of the plotted chromosomes. Spans include gaps between anchors.", 24, SLATE)
    cutoff = f"Minimum displayed span per genome is {args.min_span:,} bp." if args.min_span > 1 else "No additional span filter was applied for display."
    text(svg, 44, footer+107, f"{cutoff} The pruned nuclear tree sets the row order. Branch lengths are omitted.", 24, SLATE)
    target = args.out/"multi.svg"
    svg.save(str(target))
    root = ET.parse(target).getroot()
    count = sum(e.get("id", "").startswith("block-") for e in root.iter())
    assert count == len(blocks) and len(displayed) == count*len(tracks)
    (args.out/"display_tree.nwk").write_text(newick(tree)+";\n", encoding="utf-8")
    table(args.out/"layout.tsv", "code order seq chromosome length reversed x width y", layout)
    table(args.out/"displayed.tsv", "svg_number block code seq chromosome start end strand anchors color x_start x_end", displayed)
    table(args.out/"summary.tsv", "code species accession chromosomes with_blocks chromosome_bp total_blocks shown_blocks min_span_bp union_span_bp union_pct", summary)
    print((args.out/"summary.tsv").read_text(encoding="utf-8"))
    print("PASS shared ribbons", count, "segments", len(displayed))


if __name__ == "__main__":
    main()

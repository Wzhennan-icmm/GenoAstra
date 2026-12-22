#!/usr/bin/env python3
"""Render a phylogeny-guided atlas and GenoAstra karyotype plots.
From the GenoAstra root, run
python3 examples/primates/validation/plot_genomes.py --data wga --out figures
Coordinates are 1-based inclusive. Only named chromosomes enter the drawing.
This renderer expects approximate seed-chain PAF records from genome.py.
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
NAVY, SLATE, TEAL = "#122E46", "#425D70", "#047666"
PALE, LINE, BRANCH = "#DFE7EB", "#D2DFE5", "#72909F"
WIDTH, LEFT, RIGHT, GAP = 2420, 485, 46, 8
AREA = WIDTH - LEFT - RIGHT
YREF, YPAIR, PITCH = 193, 298, 206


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


def read_data(wd):
    taxa = list(records(wd / "panel.tsv"))
    meta = {r["code"]: r for r in taxa}
    if len(taxa) != len(meta) or "Hsap" not in meta or not 8 <= len(meta) <= 12:
        raise ValueError("Expected one human sample and 7–11 unique targets")
    table_by_code = {k: {} for k in meta}
    for row in records(wd / "chromosomes.tsv"):
        d = table_by_code[row["code"]]
        name, c = row["sequence"], row["chromosome"]
        length = int(row["length"])
        if not name or name in d or not c or length <= 0:
            raise ValueError(f"Invalid chromosome {row}")
        d[name] = (c, length)
    for code, seqs in table_by_code.items():
        labels = {c for c, _ in seqs.values()}
        if len(seqs) != len(labels) or not seqs:
            raise ValueError(f"Duplicate or missing chromosome labels for {code}")
    blocks = defaultdict(list)
    ref = table_by_code["Hsap"]
    for i, row in enumerate(records(wd / "blocks.tsv"), 1):
        code = row["code"]
        if code == "Hsap":
            continue
        b = {k: int(row[k]) for k in ("rs", "re", "qs", "qe", "n", "aligned")}
        b.update(r=row["r"], q=row["q"], strand=row["strand"], idy=float(row["idy"]), row=i)
        if not (1 <= b["rs"] <= b["re"] <= ref[b["r"]][1] and
                1 <= b["qs"] <= b["qe"] <= table_by_code[code][b["q"]][1] and
                b["strand"] in ("+", "-") and 0 <= b["idy"] <= 100 and
                b["aligned"] > 0 and b["n"] >= 1):
            raise ValueError(f"Invalid block at data row {i}")
        blocks[code].append(b)
    if set(blocks) != set(meta) - {"Hsap"}:
        raise ValueError("Expected at least one block per target")
    return meta, table_by_code, blocks


def pruned_tree(path, meta):
    """Find the Strepsirrhini split for display, prune, and preserve the unrooted splits."""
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

    outgroup = set(meta).intersection({"Lcat", "Mmur", "Cmed", "Vrub", "Eruf"})
    if not outgroup:
        raise ValueError("Expected a strepsirrhine for display")
    for n in graph:
        for m in graph[n]:
            a = oriented(n, m)
            if a and set(a.keys) == outgroup:
                t = join([oriented(m, n), a])
                if t.keys[0] != "Hsap":
                    raise ValueError("Human must be first in panel.tsv")
                return t
    raise ValueError("The selected tips do not contain the expected suborder split")


def newick(t):
    return "(" + ",".join(newick(c) for c in t.kids) + ")" if t.kids else t.keys[0]


def track(code, data):
    seqs = sorted(data[code].items(), key=lambda x: chrom_rank(x[1][0]))
    return ga.Track(dict(name=code, seqs=[(s, v[1]) for s, v in seqs]), [s for s, _ in seqs])


def pair(ref, query, blocks):
    return {ref.name+"__"+query.name: dict(blocks=blocks)}


def native(path, ref, query, blocks, data, palette, title):
    # Use short chromosome aliases only for the native display. All source IDs
    # are retained in layout.tsv, displayed_blocks.tsv and the overview SVG.
    def alias(t, c):
        return data[t.name][c][0]

    def short_track(t):
        chroms = [alias(t, c) for c in t.chroms]
        lengths = [(alias(t, c), t.lens[c]) for c in t.chroms]
        tr = ga.Track(dict(name=t.name, seqs=lengths), chroms)
        tr.flip = {alias(t, c) for c in t.flip}
        return tr

    a, b = short_track(ref), short_track(query)
    view = [dict(v, r=alias(ref, v["r"]), q=alias(query, v["q"])) for v in blocks]
    ga.RIBBON_PALETTES["primates24"] = tuple(palette[c] for c in ref.chroms)
    opts = SimpleNamespace(width=2340, track_gap=260, chrom_gap=8,
                           same_scale=True, title=title, color_by="chrom",
                           ribbon_palette="primates24", highlight=None, ribbon_opacity=0.57)
    count = ga.plot_karyotype(str(path), [a, b], pair(a, b, view), opts)
    assert count == len(view)
    # Native tooltips expect base-level alignments. Explain the seed-chain
    # proxy used by this workflow without changing any graphical element.
    svg = path.read_text(encoding="utf-8")
    svg = svg.replace("% identity", "% approximate PAF match fraction")
    svg = svg.replace(" aligned in ", " reference span in ").replace(" alignments,", " anchors,")
    svg = svg.replace("(inverted)", "(reversed on display)").replace("inverted blocks outlined", "display reversals outlined")
    path.write_text(svg, encoding="utf-8")
    ET.parse(path)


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
        c = TEAL if code == "Hsap" else NAVY
        svg.add(f'<circle cx="146" cy="{yy}" r="5" fill="{c}"/>')


def label_chromosomes(svg, track, data, baseline):
    # Keep labels out of the ribbons. Stagger very short neighboring chromosomes.
    occupied = [-1e6]*3
    for c in track.chroms:
        name = data[track.name][c][0] + ("′" if c in track.flip else "")
        x = track.x0[c] + 0.5*track.lens[c]*track.scale
        size = (15 if len(track.chroms)>=30 else 17) if len(name) < 5 else 14
        half = 0.32*size*(len(name)-0.42*int(name.endswith("′")))
        row = next((i for i, end in enumerate(occupied) if x-half > end+3), None)
        if row is None:
            raise ValueError(f"Crowded labels at {track.name} {name}")
        occupied[row] = x+half
        if row:
            pathline(svg, f"M{x:.1f},{baseline-15} v{17*row}", BRANCH, 1)
        text(svg, x, baseline+18*row, name, size, SLATE, anchor="middle")


def bar(svg, t, y, height, data, colors=None):
    for c in t.chroms:
        label, length = data[t.name][c]
        tooltip = f"{t.name} {label} · {c} · {length:,} bp"
        if c in t.flip:
            tooltip += " · display reversed"
        rect(svg, t.x0[c], y, length*t.scale, height,
             colors[c] if colors else PALE, tooltip, radius=2)


def ribbons(svg, ref, query, blocks, top, bottom, palette):
    mid = (top+bottom)/2
    for b in sorted(blocks, key=lambda b: (-b["aligned"], b["row"])):
        r, q = b["r"], b["q"]
        x1, x2 = ref.x(r, b["rs"]-1), ref.x(r, b["re"])
        z1, z2 = query.x(q, b["qs"]-1), query.x(q, b["qe"])
        if b["strand"] == "-":
            z1, z2 = z2, z1
        d = (f"M{x1:.2f},{top} C{x1:.2f},{mid} {z1:.2f},{mid} {z1:.2f},{bottom} "
             f"L{z2:.2f},{bottom} C{z2:.2f},{mid} {x2:.2f},{mid} {x2:.2f},{top} Z")
        tip = (f"{r} {b['rs']:,}–{b['re']:,} / {q} {b['qs']:,}–{b['qe']:,} "
               f"({b['strand']}) / block {b['row']}")
        svg.add(f'<path d="{d}" fill="{palette[r]}" fill-opacity="0.53">'
                f'<title>{ga.esc(tip)}</title></path>')
        rect(svg, min(z1, z2), bottom, abs(z2-z1), 15, palette[r], tip)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--data", required=True, type=Path)
    cli.add_argument("--out", required=True, type=Path)
    cli.add_argument("--tree", type=Path, default=Path("examples/primates/results/current/all/tree.nwk"))
    cli.add_argument("--min-span", type=int, default=500000,
                     help="Minimum length of a displayed block on each genome, in bp")
    args = cli.parse_args()
    if args.min_span < 1:
        cli.error("Choose a positive display threshold")
    meta, data, blocks = read_data(args.data)
    tree = pruned_tree(args.tree, meta)
    codes = tree.keys[1:]
    tracks = {k: track(k, data) for k in tree.keys}
    ref = tracks["Hsap"]
    if len(ref.chroms) > len(COLORS):
        raise ValueError("Expected no more than 24 GRCh38 chromosomes")
    palette = ga.chrom_colors(ref, COLORS)
    min_span = args.min_span
    rows, selected, layout = [], [], []
    visible = {}
    for code in codes:
        query = tracks[code]
        visible[code] = [b for b in blocks[code] if
                         min(b["re"]-b["rs"]+1, b["qe"]-b["qs"]+1) >= min_span]
        ga.auto_orient_order([ref, query], pair(ref, query, blocks[code]),
                             SimpleNamespace(reorder="auto", orient="auto"))
    scale = min((AREA-GAP*(len(t.chroms)-1))/t.total() for t in tracks.values())
    if scale <= 0:
        raise ValueError("Too many chromosomes for the canvas")
    for t in tracks.values():
        t.layout(LEFT, AREA, GAP, scale)
        assert t.x_right <= WIDTH-RIGHT+0.001
        for i, c in enumerate(t.chroms, 1):
            label, length = data[t.name][c]
            layout.append([t.name, meta[t.name]["accession"], i, c, label, length,
                           int(c in t.flip), palette.get(c, "") if t.name == "Hsap" else ""])
    (args.out / "native").mkdir(parents=True, exist_ok=True)
    (args.out / "display_tree.nwk").write_text(newick(tree)+";\n", encoding="utf-8")
    footer = YPAIR + len(codes)*PITCH
    title = f"Chromosome synteny across {len(meta)} primate genomes"
    svg = ga.SVG(WIDTH, footer+129, title)
    rect(svg, 0, 0, WIDTH, svg.h, "#FFFFFF")
    text(svg, 43, 49, "GenoAstra", 31, TEAL, True)
    text(svg, 42, 114, title, 51, NAVY, True)
    text(svg, LEFT, 158, "Human chromosome", 19, SLATE, True)
    text(svg, WIDTH-RIGHT, 158, "GRCh38.p14", 19, SLATE, True, "end")
    # A fixed physical scale applies to every chromosome on every row.
    scale_width = scale*500000000
    z = WIDTH-RIGHT
    pathline(svg, f"M{z-scale_width:.1f},86 v12 H{z} v-12", NAVY, 2.6)
    for i in range(1,5):
        pathline(svg, f"M{z-i*scale_width/5:.1f},91 V98", NAVY, 2)
    text(svg, z-scale_width/2, 75, "500 Mb", 23, NAVY, True, "middle")
    text(svg, 169, YREF+6, "Homo sapiens", 26, NAVY, True, italic=True)
    text(svg, 169, YREF+35, "Reference", 21, TEAL, True)
    bar(svg, ref, YREF-17, 27, data, palette)
    label_chromosomes(svg, ref, data, YREF+33)
    ypos = {"Hsap": YREF}
    for j, code in enumerate(codes):
        q = tracks[code]
        spans = visible[code]
        total = len(blocks[code])
        species = meta[code]["species"].replace("_", " ")
        common = NAMES.get(code, code)
        # Only chromosome-resolved coordinates are plotted. Each row compares
        # its target directly to human, never to a neighboring query species.
        y = YPAIR+j*PITCH
        ypos[code] = y+52
        pathline(svg, f"M164,{y-22} H{WIDTH-RIGHT}", LINE, 1.4)
        text(svg, 169, y+31, species, min(24, 304/(0.59*len(species))), NAVY, True, italic=True)
        text(svg, 169, y+64, common, min(21, 303/(0.58*len(common))), SLATE)
        text(svg, 169, y+99, f"{len(spans):,} / {total:,} blocks", 19, TEAL, True)
        bar(svg, ref, y, 9, data, palette)
        bar(svg, q, y+104, 15, data)
        ribbons(svg, ref, q, spans, y+9, y+104, palette)
        label_chromosomes(svg, q, data, y+141)
        rows.append([code, meta[code]["species"], meta[code]["accession"], len(q.chroms),
                     q.total(), len(q.flip), total, len(spans), min_span,
                     len({b["q"] for b in spans}), len({b["r"] for b in spans})])
        for b in spans:
            selected.append([code, b["row"], data["Hsap"][b["r"]][0], data[code][b["q"]][0],
                             *[b[k] for k in "r rs re q qs qe strand n aligned idy".split()]])
        native(args.out/"native"/(code+".svg"), ref, q, spans, data, palette,
               f"Homo sapiens and {species}  /  minimum block span {min_span:,} bp on each side")
    render_tree(svg, tree, ypos)
    pathline(svg, f"M42,{footer-20} H{WIDTH-RIGHT}", LINE, 2)
    text(svg, 43, footer+16, "Each row links human chromosomes (top) to one query genome (bottom). Colors identify the human chromosome. Gray segments lack a displayed block.", 22, NAVY)
    text(svg, 43, footer+54, f"Counts give displayed / total blocks. Ribbons span at least {min_span:,} bp on both genomes and may include gaps. A prime (′) marks a chromosome reversed for display.", 22, SLATE)
    text(svg, 43, footer+92, "The pruned nuclear tree sets row order. Branch lengths are omitted. Chromosomes use one scale. Links are approximate chains from 100 kb human tiles.", 22, SLATE)
    svg.save(str(args.out/"primates.svg"))
    ET.parse(args.out/"primates.svg")
    table(args.out/"layout.tsv", "code accession display_order sequence chromosome length display_reversed human_color", layout)
    table(args.out/"displayed_blocks.tsv", "code input_row human_chr target_chr r rs re q qs qe strand n anchored_reference_bp approximate_match_pct", selected)
    table(args.out/"summary.tsv", "code species accession chromosomes chrom_bases reversed_for_display input_blocks displayed_blocks min_span target_chr_with_blocks reference_chr_with_blocks", rows)
    assert len(selected) == sum(r[7] for r in rows)
    print((args.out/"summary.tsv").read_text())
    print(f"GenoAstra drew {len(selected):,} blocks across {len(codes)} comparisons.")


if __name__ == "__main__":
    main()

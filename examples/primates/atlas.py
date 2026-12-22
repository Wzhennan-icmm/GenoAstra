#!/usr/bin/env python3
"""Summarize anchors.py and fit.py outputs. Run at the GenoAstra repository root."""
import argparse
import csv
import hashlib
import html
from collections import Counter, defaultdict
from pathlib import Path
import sys

sys.path.insert(0, str(Path("scripts").resolve()))
import mumsyn as ga

WET = set("Alan Pcoq Cmaj Cmed Mmur Lcat Psim Eruf Vrub Dmad Ogar".split())
CHRS = ["chr" + str(i) for i in range(1, 23)]
NAVY, SLATE, RULE = "#122E45", "#415E73", "#D3E0E7"
GREEN, ORANGE, GREY = "#126E68", "#B04A20", "#D9E1E6"
HEAT = ["#EEF3F6", "#C0DFDD", "#76C4BB", "#369B9B", "#156A80", "#153D63"]
TOP, STEP = 221, 31


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as fp:
        return list(csv.DictReader(fp, delimiter="\t"))


def table(path, fields, rows):
    with path.open("w", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields.split(), delimiter="\t", extrasaction="ignore",
                           lineterminator="\n", restval="NA")
        w.writeheader()
        w.writerows(rows)


def order_tree(nwk, panel):
    codes = {r["species"].replace(" ", "_"): c for c, r in panel.items()}
    root = ga.parse_newick(nwk.strip())
    adj = defaultdict(dict)
    leaf = {}
    for node in ga.tree_nodes(root):
        if node.parent:
            adj[node.parent][node] = adj[node][node.parent] = node.support
        if not node.children:
            leaf[node] = codes[node.name.replace(" ", "_")]
    if len(set(leaf.values())) != len(leaf):
        raise ValueError("Duplicate tree tip")
    if len(adj[root]) == 2:
        a, b = adj[root]
        s = adj[root][a] or adj[root][b]
        del adj[a][root], adj[b][root], adj[root]
        adj[a][b] = adj[b][a] = s
        root = a
    rank = {x: i for i, x in enumerate(panel)}
    tips = set(leaf.values())
    wet = tips & WET

    def orient(n, parent=None, support=""):
        children = [orient(v, n, s) for v, s in adj[n].items() if v is not parent]
        children.sort(key=lambda c: c["rank"])
        labels = [k for c in children for k in c["keys"]] if children else [leaf[n]]
        return dict(children=children, support=support, keys=labels, rank=min(rank[x] for x in labels),
                    depth=1 + max((c["depth"] for c in children), default=-1))

    if wet and tips - wet:
        for a in adj:
            for b, s in adj[a].items():
                if set(orient(a, b)["keys"]) == wet:
                    # The two display branches depict one unrooted split. Label it once.
                    arms = [orient(b, a, s), orient(a, b)]
                    return (dict(children=arms, support="", keys=arms[0]["keys"] + arms[1]["keys"],
                                 depth=1 + max(c["depth"] for c in arms)),
                            "Display root at the Strepsirrhini–Haplorhini split")
    return orient(root), "Input node retained for display (no exact suborder split)"


def collect(args, panel):
    paths = defaultdict(list)
    for p in args.data.rglob("*"):
        if p.is_file() and p.name.endswith((".anchors.tsv", ".blocks.tsv", ".qc")):
            paths[p.name].append(p)

    def find(name):
        found = paths[name]
        if not found:
            raise FileNotFoundError(name)
        if len(found) > 1 and len({hashlib.sha256(p.read_bytes()).digest() for p in found}) > 1:
            raise ValueError("Conflicting copies of " + name)
        return found[0]

    ref = {r["key"]: r["r"] for r in read(find("Hsap.anchors.tsv"))}
    denom = Counter(ref.values())
    if set(denom) != set(CHRS):
        raise ValueError("Expected all 22 GRCh38 autosomes")
    keys = sorted((int(k.split("_")[1]), k) for k, c in ref.items() if c == "chr1")
    records, bychr, tracks, blocks = {}, [], {}, []
    for code, m in panel.items():
        rec = dict(m, human_candidates=len(ref), data="missing")
        records[code] = rec
        if not paths[code + ".anchors.tsv"]:
            continue
        alns = read(find(code + ".anchors.tsv"))
        eligible = {a["key"]: a["r"] for a in alns}
        if len(alns) != len(eligible) or any(ref.get(k) != c for k, c in eligible.items()):
            raise ValueError(f"Invalid reference keys for {code}")
        hits = Counter(eligible.values())
        chain = {}
        bs = read(find(code + ".blocks.tsv"))
        count, rev = Counter(), Counter()
        for i, b in enumerate(bs, 1):
            c = b["r"]
            strand = b["strand"]
            members = b["keys"].split(",")
            if len(members) != int(b["n"]) or strand not in "+-":
                raise ValueError(f"Invalid block in {code}")
            for k in members:
                if eligible.get(k) != c or k in chain:
                    raise ValueError(f"Inconsistent chain member {k} in {code}")
                chain[k] = (b["q"], strand)
            count[c] += 1
            rev[c] += int(strand == "-")
            if c == "chr1":
                blocks.append(dict(code=code, block=i, **b))
        qc = find(code + ".qc").read_text().strip().split()
        if qc[0] != code or list(map(int, qc[5:9])) != [len(eligible), len(bs), len(chain), sum(rev.values())]:
            raise ValueError(f"Counts disagree with {code}.qc")
        totals = Counter(ref[k] for k in chain)
        chr1 = {k: chain.get(k, ("", "U") if k in eligible else ("", "M")) for _, k in keys}
        tracks[code] = chr1
        rec.update(data="present", eligible=len(eligible), chained=len(chain), blocks=len(bs),
                   reverse_blocks=sum(rev.values()), fraction=len(chain)/len(ref), totals=totals,
                   chr1_sequences=len({q for q, _ in chr1.values() if q}), chr1_chained=totals["chr1"],
                   chr1_blocks=count["chr1"], chr1_reverse=sum(s == "-" for q, s in chr1.values()))
        for c in CHRS:
            bychr.append(dict(code=code, chromosome=c, candidates=denom[c], eligible=hits[c],
                              chained=totals[c], fraction=round(totals[c]/denom[c], 6),
                              blocks=count[c], reverse_blocks=rev[c]))
    return records, bychr, tracks, blocks, denom, keys


class SVG:
    def __init__(self, title, subtitle, height):
        self.lines = [f'<svg xmlns="http://www.w3.org/2000/svg" width="1960" height="{height}" viewBox="0 0 1960 {height}">',
                      f'<title>{html.escape(title)}</title>', '<rect width="100%" height="100%" fill="white"/>',
                      '<g font-family="Arial,Helvetica,sans-serif">']
        self.text(35, 49, title, 34, NAVY, True)
        self.text(36, 84, subtitle, 20, SLATE)

    def text(self, x, y, s, size=17, color=NAVY, bold=False, anchor="start", style=""):
        self.lines.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{700 if bold else 400}" '
                          f'text-anchor="{anchor}" {style}>{html.escape(str(s))}</text>')

    def rect(self, x, y, w, h, col):
        self.lines.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{col}"/>')

    def path(self, d, c, width=1.7):
        self.lines.append(f'<path d="{d}" fill="none" stroke="{c}" stroke-width="{width}"/>')

    def save(self, path):
        path.write_bytes(("\n".join(self.lines) + "\n</g></svg>\n").encode("utf8"))


def heat(f):
    v = max(0, min(5, f * 5))
    i = min(4, int(v))
    def rgb(j):
        return [int(HEAT[j][k:k+2], 16) for k in (1, 3, 5)]
    return "#" + "".join(f"{round(a+(b-a)*(v-i)):02x}" for a, b in zip(rgb(i), rgb(i+1)))


def draw(args, tree, note, fit, rows, tracks, denom, keys):
    pos = {c: TOP + STEP*i for i, c in enumerate(rows)}
    end = TOP + len(rows)*STEP
    n = sum(c in tracks for c in rows)
    title = f"Primate phylogeny and autosomal anchor recovery  /  {len(tree['keys'])} tips"
    a = SVG(title, f"{fit}   •   {note}   •   Branch lengths omitted", end+109)
    a.text(36, 130, "Branch support (%)", 18, SLATE, True)
    a.text(260, 130, "Below 95%", 18, ORANGE, True)
    a.text(585, 130, "Chained anchors / human candidates", 18, SLATE, True)
    hx = 935
    for i in range(200):
        a.rect(hx+3*i, 106, 3.1, 17, heat(i/199))
    for i in range(6):
        a.text(hx+120*i, 143, f"{i*20}%", 15, SLATE, anchor="middle")
    a.text(1610, 128, f"{sum(denom.values()):,} human candidates", 18, NAVY, True)
    for x, t in [(36, "Topology"), (522, "Code"), (586, "Species"), (870, "Assembly")]:
        a.text(x, 180, t, 17, SLATE, True)
    for j, c in enumerate(CHRS):
        x = 989 + j*34
        a.text(x, 180, c[3:], 17, SLATE, True, "middle")
        a.text(x, 198, denom[c], 12, SLATE, False, "middle")
    for x, t in [(1798, "Chained"), (1867, "Rate"), (1936, "Blocks")]:
        a.text(x, 180, t, 16, SLATE, True, "end")
    a.path("M32 203H1938", RULE)

    def draw_node(node):
        x = round(499 - node["depth"]*462/tree["depth"], 1)
        if not node["children"]:
            return x, pos[node["keys"][0]]
        links = [draw_node(child) for child in node["children"]]
        y = round((links[0][1]+links[-1][1])/2, 1)
        a.path(f"M{x} {links[0][1]}V{links[-1][1]}", SLATE)
        for child, (xx, yy) in zip(node["children"], links):
            a.path(f"M{x} {yy}H{xx}", SLATE)
            s = child["support"]
            if s and child["children"]:
                val = float(s)
                label = f"{val:g}"
                size = min(14, (xx-x-3)/(0.61*len(label)))
                mid = (xx+x)/2
                box = size*0.58*len(label)+2
                a.rect(round(mid-box/2, 1), yy-size/2-1, round(box, 1), size+2, "white")
                a.text(round(mid, 1), round(yy+size*0.35, 1), label, round(size, 1),
                       ORANGE if val < 95 else NAVY, True, "middle")
        return x, y

    draw_node(tree)
    b = SVG("Chromosome 1  /  Local order and orientation across primate assemblies",
            f"Human GRCh38 coordinates   •   {denom['chr1']:,} candidate windows   •   {n} assemblies with files   •   Same tip order as the phylogeny",
            end+109)
    colors = ["#086A79", "#43A99F", "#B84F21", "#EB964B", "#8594AC", "#DCE3EB"]
    for x, idx, label in [(36, 0, "Forward"), (255, 2, "Reverse"), (485, 4, "Mapped outside chains"), (812, 5, "No retained hit")]:
        b.rect(x, 112, 20, 18, colors[idx])
        if idx < 4:
            b.rect(x+21, 112, 20, 18, colors[idx+1])
        b.text(x+52, 128, label, 18)
    b.text(1100, 128, "White gaps lack human candidates. Shade changes mark new query sequences.", 17, SLATE)
    start, width = 397, 1330
    for x, t in [(36, "Code"), (107, "Species")]:
        b.text(x, 180, t, 17, SLATE, True)
    for x, t in [(1810, "Chained"), (1874, "Seqs"), (1936, "Blocks")]:
        b.text(x, 180, t, 16, SLATE, True, "end")
    # The 140 kb selection grid, anchored at the 0-based start used by anchors.py.
    def pixel(bp):
        return start + width*bp/248956422
    for mb in range(0, 249, 20):
        x = round(pixel(mb*1000000), 1)
        b.text(x, 180, f"{mb}" + (" Mb" if mb == 240 else ""), 16, SLATE, True, "middle")
        b.path(f"M{x} 188V202", SLATE)
    b.path(f"M{start} 202h{width}", SLATE)
    for j, (code, r) in enumerate(rows.items()):
        y = pos[code]
        if j % 2 == 0:
            a.rect(513, y-14, 1428, 29, "#F4F7F9")
            b.rect(28, y-14, 1913, 29, "#F4F7F9")
        col = GREEN if code == "Hsap" else NAVY
        for svg, left in [(a, 522), (b, 36)]:
            svg.text(left, y+6, code, 16, col, True)
            svg.text(left+65, y+6, r["species"].replace("_", " "), 16, col, style='font-style="italic"')
        a.text(870, y+6, r["level"], 15, SLATE)
        if code not in tracks:
            a.text(976, y+6, "Missing input", 15, ORANGE)
            b.text(400, y+6, "Missing input", 15, ORANGE)
            continue
        for i, c in enumerate(CHRS):
            a.rect(973+i*34, y-13, 32, 26, heat(r["totals"][c]/denom[c]))
        for x, val in [(1798, f"{r['chained']:,}"), (1867, f"{r['fraction']:.1%}"), (1936, f"{r['blocks']:,}")]:
            a.text(x, y+6, val, 16, col, False, "end")
        for x, val in [(1810, f"{r['chr1_chained']:,}"), (1874, r["chr1_sequences"]), (1936, r["chr1_blocks"])]:
            b.text(x, y+6, val, 16, col, False, "end")
        runs, previous, shade = [], None, 0
        for coordinate, key in keys:
            tile = (coordinate-1-100000)//140000
            q, s = tracks[code][key]
            if q:
                if previous and previous != q:
                    shade = 1-shade
                previous = q
            color = {"+": shade, "-": 2+shade, "U": 4, "M": 5}[s]
            if runs and runs[-1][1] == tile and runs[-1][2] == color:
                runs[-1][1] += 1
            else:
                runs.append([tile, tile+1, color])
        paths = defaultdict(list)
        for lo, hi, color in runs:
            left = pixel(max(0, 100000 + lo*140000 - 52000))
            right = pixel(min(248956422, 100000 + hi*140000 - 52000))
            paths[color].append(f"M{left:.2f} {y}H{right:.2f}")
        for color, fragments in paths.items():
            b.path("".join(fragments), colors[color], 22)
    for svg in [a, b]:
        svg.path(f"M32 {end-9}H1938", RULE)
    a.text(36, end+24, "Each column shows a human autosome. Numbers below chromosome labels give self-filtered 3 kb windows. The human row is a self-alignment control.", 18, SLATE)
    a.text(36, end+57, "The heatmap uses all mapped windows, while tree fitting selects a subset. Assembly continuity and divergence affect recovery. Blank tree rows have no inferred placement.", 18, SLATE)
    b.text(36, end+24, "Each stripe represents one 140 kb sampling cell. Only a 3 kb window was queried. Seqs counts distinct query sequences in chr1 chains. Shade alternates at sequence changes.", 18, SLATE)
    b.text(36, end+57, "Orientation is relative to GRCh38. Reverse scaffolds can reflect assembly orientation. Missing hits alone cannot establish deletions.", 18, SLATE)
    a.save(args.out / "atlas.svg")
    b.save(args.out / "chr1.svg")



def main():
    cli = argparse.ArgumentParser(description=__doc__)
    for opt in ["data", "panel", "result", "out"]:
        cli.add_argument("--" + opt, type=Path, required=True)
    args = cli.parse_args()
    panel = {r["code"]: r for r in read(args.panel)}
    tree, note = order_tree((args.result/"all"/"tree.nwk").read_text(), panel)
    fit = "Support values from the input tree"
    if (args.result/"summary.tsv").exists():
        row = next(r for r in read(args.result/"summary.tsv") if r["panel"] == "all")
        fit = f"{row['method']}   •   {row['loci']} loci"
    records, bychr, tracks, blocks, denom, keys = collect(args, panel)
    rows = {k: records[k] for k in tree["keys"] + [k for k in panel if k not in tree["keys"]]}
    for c, r in rows.items():
        r["in_tree"] = int(c in tree["keys"])
    args.out.mkdir(exist_ok=True, parents=True)
    table(args.out/"summary.tsv", "code species accession level in_tree data human_candidates eligible chained fraction blocks reverse_blocks chr1_chained chr1_reverse chr1_sequences chr1_blocks", rows.values())
    table(args.out/"autosomes.tsv", "code chromosome candidates eligible chained fraction blocks reverse_blocks", bychr)
    table(args.out/"chr1_blocks.tsv", "code block r rs re q qs qe strand n aligned idy keys", blocks)
    draw(args, tree, note, fit, rows, tracks, denom, keys)
    (args.out/"README.md").write_text(f"""# Primate phylogeny and collinearity

Run from the GenoAstra checkout after anchors.py and fit.py.

```sh
python3 examples/primates/atlas.py --data collected --panel examples/primates/panel.tsv --result result --out atlas
```

[Atlas](atlas.svg) pairs {len(tree["keys"])} inferred tips with the panel. {fit}. {note}. Branch labels retain the input split support (%) and the display root adds no independent support value. Species outside the tree follow the last tip.

[Summary](summary.tsv) and [autosomes](autosomes.tsv) count distinct candidate windows retained in GenoAstra blocks. Rates use all self-filtered Hsap windows on the corresponding chromosomes as denominators. These rates quantify sparse anchor recovery. The human row measures self-chaining. Assembly fragmentation, divergence, filtering and reference ascertainment affect all comparisons.

[Chromosome 1](chr1.svg) shows one sampling cell per human window on the GRCh38 grid. Adjacent cells of the same color may belong to separate blocks. Shade alternates only when successive chained anchors change query sequence. Use [block coordinates](chr1_blocks.tsv) for exact boundaries, sequence IDs and member keys. Coordinates are 1-based inclusive. Block spans include unobserved gaps and do not measure aligned sequence length.
""", encoding="utf8")
    print(f"{len(tree['keys'])} tips, {len(tracks)} assemblies, {sum(denom.values())} human candidates")


if __name__ == "__main__":
    main()

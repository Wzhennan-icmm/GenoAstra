#!/usr/bin/env python3
"""Summarize GenoAstra all-pairs data and render the Oryzeae 17-assembly figures.

Run from the directory containing nuclear.tsv and runs/. Requires Python 3.9+.
For PDF and PNG install librsvg2-bin. Windows fallback: ReportLab + pdftoppm.
--from-log accepts a complete text log to regenerate figures and summary tables.
Only the full run, not a log replay, exports all unplotted block coordinates.
"""
import argparse
import csv
import hashlib
import html
import itertools
import json
import math
import re
import shutil
import statistics
import subprocess
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path


# ID, species, accession or material, genome group. This order is for display.
INFO = {
    "Osat": ("Oryza sativa", "Nipponbare", "AA"),
    "Oruf": ("Oryza rufipogon", "W1943", "AA"),
    "CW09": ("Oryza rufipogon", "CW09", "AA"),
    "Oniv": ("Oryza nivara", "IRGC 100897", "AA"),
    "Obar": ("Oryza barthii", "IRGC 105608", "AA"),
    "NH281": ("Oryza barthii", "NH281", "AA"),
    "Ogla": ("Oryza glaberrima", "CG14", "AA"),
    "NH271": ("Oryza glaberrima", "NH271", "AA"),
    "Oglu": ("Oryza glumipatula", "GEN1233_2", "AA"),
    "W97": ("Oryza glumipatula", "W_97", "AA"),
    "Olon": ("Oryza longistaminata", "W11", "AA"),
    "Omer": ("Oryza meridionalis", "W2112", "AA"),
    "Opun": ("Oryza punctata", "IRGC 105690", "BB"),
    "Oaus": ("Oryza australiensis", "IRGC 100882", "EE"),
    "Obra": ("Oryza brachyantha", "IRGC 101232", "FF"),
    "Omey": ("Oryza meyeriana", "IRGC 106473", "GG"),
    "Lper": ("Leersia perrieri", "IRGC 105164", "Outgroup"),
}
IDS = list(INFO)
CHRS = range(1, 13)
ADJ = list(zip(IDS, IDS[1:]))
PAIRS = list(itertools.combinations(IDS, 2))
THRESHOLD = 250_000
COLORS = {
    "estuary": ("#628CB1", "#D58A42", "#488F86", "#AD5266", "#294863"),
    "meadow": ("#479887", "#E59B57", "#607FAC", "#AE526B", "#245B56"),
    "dusk": ("#8978B8", "#D3A135", "#4D92A1", "#BE5866", "#494267"),
    "clay": ("#C57965", "#38869C", "#8D8850", "#775795", "#653F3C"),
    "accessible": ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#263B50"),
    "classic": ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#273F62"),
}
INK, TEXT, FAINT, RULE = "#183447", "#455F72", "#F2F6F8", "#CCD9DF"
BLUE, RUST = "#235B85", "#9B481E"
CLASSES = ("same_forward", "same_reverse", "different_forward", "different_reverse")
GROUPS = ["Within species", "AA across species", "AA vs other Oryza",
          "Non-AA Oryza pairs", "Against Leersia"]
BLOCK_KEYS = ("assembly_a", "assembly_b", "row_id", "seq_a", "start_a", "end_a",
              "seq_b", "start_b", "end_b", "strand", "alignments", "aligned_bp", "identity_pct")


def must(cond, message):
    if not cond:
        raise ValueError(message)


def write_table(path, rows, keys=None):
    rows = list(rows)
    if keys is None:
        keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, fieldnames=keys, delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def group(a, b):
    if INFO[a][0] == INFO[b][0]:
        return GROUPS[0]
    if "Lper" in (a, b):
        return GROUPS[4]
    return GROUPS[3 - sum(INFO[s][2] == "AA" for s in (a, b))]


def category(r):
    return 2 * (r["seq_a"] != r["seq_b"]) + (r["strand"] == "-")


def logline(key, row):
    print("R17" + key, json.dumps(row, separators=(",", ":"), allow_nan=False))


def replay(path):
    records = defaultdict(list)
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        m = re.search(r"\bR17(CHR|PAIR|BLOCK|SUMMARY) ([\[{].*)$", line)
        if m:
            records[m[1]].append(json.loads(m[2]))
    must(len(records["SUMMARY"]) == 1, "Expected one summary in the log")
    return records


def read_blocks(root, a, b):
    tag = a + "__" + b
    path = root / "pairs" / (tag + ".blocks.tsv")
    with path.open(encoding="utf-8-sig") as f:
        header = f.readline().rstrip().split("\t")
        must(header[:4] == ["#" + a + "_seq", "start", "end", b + "_seq"]
             and header[6:9] == ["strand", "alignments", "aligned_bp"], f"Unexpected header {path}")
        for i, line in enumerate(f, 1):
            data = line.split()
            must(len(data) == 10, f"Malformed block {tag} row {i}")
            yield [a, b, i, *map(int, data[:6]), data[6], int(data[7]), int(data[8]), float(data[9])]


def load_data(base, log, partial):
    original = log is None
    if original:
        with (base / "nuclear.tsv").open(encoding="utf-8-sig") as f:
            sizes = [(r["id"], int(r["chromosome"]), int(r["length"]))
                     for r in csv.DictReader(f, delimiter="\t")]
    else:
        records = replay(log)
        sizes = records["CHR"]
        logged_pairs = {(r["assembly_a"], r["assembly_b"]): r for r in records["PAIR"]}
        must(len(logged_pairs) == len(records["PAIR"]), "Duplicate pair metadata in log")
        logged_blocks = defaultdict(list)
        for row in records["BLOCK"]:
            logged_blocks[tuple(row[:2])].append(row)
    lengths = {(s, i): n for s, i, n in sizes}
    must(len(sizes) == len(lengths) == 204 and set(lengths) == set(itertools.product(IDS, CHRS))
         and min(lengths.values()) > 0, "Expected 12 distinct nuclear chromosomes for each assembly")
    totals = {s: sum(lengths[s, i] for i in CHRS) for s in IDS}
    stats, all_rows, shown, missing = {}, [], [], []
    for u, v in PAIRS:
        directions = [(u, v), (v, u)]
        if original:
            sources = [(a, b) for a, b in directions if (base / "runs" / (a + "__" + b) / "stats.json").exists()]
        else:
            sources = [p for p in directions if p in logged_pairs]
        if not sources and partial:
            missing.append([u, v])
            continue
        must(len(sources) == 1, f"Expected one alignment for {u}, {v}, found {len(sources)}")
        a, b = sources[0]
        tag = a + "__" + b
        if original:
            root = base / "runs" / tag
            r = json.loads((root / "stats.json").read_text(encoding="utf-8"))
            rows = read_blocks(root, a, b)
        else:
            r, rows = logged_pairs[a, b], logged_blocks[a, b]
        must((r["assembly_a"], r["assembly_b"]) == (a, b), tag + " mislabeled stats")
        for side, s in (("a", a), ("b", b)):
            L = r["len_" + side]
            cov = r["aligned_" + side]
            must(L == totals[s] and 0 < cov <= L, f"{tag} length or coverage mismatch for {s}")
            r["coverage_" + side + "_pct"] = round(100 * cov / L, 6)
        must(0 <= r["identity_pct"] <= 100 and r["n_alns"] > 0, tag + " invalid filtered alignments")
        r["mean_coverage_pct"] = round(50 * (r["aligned_a"] / r["len_a"] + r["aligned_b"] / r["len_b"]), 6)
        r["comparison_group"] = group(a, b)
        r["adjacent"] = int((u, v) in ADJ)
        n = rev = same = drawn = 0
        row_ids = set()
        for row in rows:
            must(len(row) == len(BLOCK_KEYS), f"{tag} incorrect number of block fields")
            block = dict(zip(BLOCK_KEYS, row))
            num = block["row_id"]
            must(1 <= num <= r["blocks"] and num not in row_ids, f"{tag} invalid block index {num}")
            row_ids.add(num)
            for side, s in (("a", a), ("b", b)):
                must(1 <= block["start_" + side] <= block["end_" + side] <= lengths[s, block["seq_" + side]],
                     f"{tag} out-of-bounds coordinates at {num}")
            must(block["strand"] in ("+", "-") and block["alignments"] > 0 and block["aligned_bp"] > 0
                 and 0 <= block["identity_pct"] <= 100, f"{tag} bad block values at {num}")
            n += 1
            rev += block["strand"] == "-"
            same += block["seq_a"] == block["seq_b"]
            if original:
                all_rows.append(block)
            if r["adjacent"] and block["aligned_bp"] >= THRESHOLD:
                shown.append(block)
                drawn += 1
            else:
                must(original, "Log contains a block outside the plotted selection")
        if original:
            must((n, rev, same) == (r["blocks"], r["reverse_blocks"], r["same_number"]),
                 f"{tag} block counts disagree with stats.json")
        else:
            must(drawn == r["displayed"], f"{tag} incomplete log")
        r["displayed"] = drawn
        stats[u, v] = r
    must(stats, "No pairwise results")
    if not original:
        must(len(stats) == len(logged_pairs) and len(shown) == len(records["BLOCK"]),
             "Unexpected entries in replay")
    return lengths, totals, stats, all_rows, shown, missing


def summarize(lengths, totals, stats, shown, missing):
    groups = {}
    for key in GROUPS:
        p = [r for r in stats.values() if r["comparison_group"] == key]
        groups[key] = {"n": len(p)}
        for field in ("mean_coverage_pct", "identity_pct"):
            groups[key][field] = round(statistics.median(r[field] for r in p), 5) if p else None
    counts = Counter(category(b) for b in shown)
    classes = {name: counts[i] for i, name in enumerate(CLASSES)}
    return {"assemblies": len(IDS), "species_including_outgroup": len(set(r[0] for r in INFO.values())),
            "chromosomes": len(lengths), "nuclear_bp": sum(totals.values()), "pairs": len(stats),
            "missing_pairs": missing, "blocks": sum(r["blocks"] for r in stats.values()),
            "adjacent_pairs": sum(r["adjacent"] for r in stats.values()),
            "adjacent_blocks": sum(r["blocks"] for r in stats.values() if r["adjacent"]),
            "threshold_bp": THRESHOLD, "displayed_blocks": len(shown), "classes": classes,
            "group_medians": groups}


def fmt(v):
    return f"{v:.4f}".rstrip("0").rstrip(".") if not isinstance(v, int) else str(v)


class Figure:
    def __init__(self, w, h, title):
        self.items = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
                      'font-family="Liberation Sans,Arial,sans-serif" role="img">',
                      f'<title>{html.escape(title)}</title>']
        self.box(0, 0, w, h, "#FFFFFF")

    def text(self, x, y, text, size=18, color=TEXT, face="", anchor="start"):
        weight = 700 if "b" in face else 400
        style = "italic" if "i" in face else "normal"
        self.items.append(f'<text x="{fmt(x)}" y="{fmt(y)}" font-size="{size}" fill="{color}" '
                          f'text-anchor="{anchor}" font-style="{style}" font-weight="{weight}">'
                          f'{html.escape(str(text))}</text>')

    def box(self, x, y, w, h, fill, radius=0, tip=""):
        title = f'<title>{html.escape(tip)}</title>' if tip else ""
        self.items.append(f'<rect x="{fmt(x)}" y="{fmt(y)}" width="{fmt(w)}" height="{fmt(h)}" '
                          f'fill="{fill}" rx="{radius}">{title}</rect>')

    def xml(self):
        return "\n".join(self.items + ["</svg>", ""])


def ribbons(key, lengths, totals, stats, shown, meta):
    colors = COLORS[key]
    bar = colors[4]
    W, H, x0, x1, y0, pitch, gap = 2048, 1810, 334, 1746, 198, 93, 12
    title = "Chromosome synteny across 17 Oryzeae assemblies"
    g = Figure(W, H, title)
    t, box = g.text, g.box
    t(36, 54, title, 37, INK, "b")
    t(W-36, 51, f'{meta["adjacent_pairs"]} of 16 adjacent pairs     /     {len(shown):,} ribbons', 22, bar, "b", "end")
    columns = {i: max(lengths[s, i] for s in IDS) for i in CHRS}
    scale = (x1-x0-11*gap) / sum(columns.values())
    run = x0
    centers = {}
    for i in CHRS:
        width = columns[i]*scale
        centers[i] = run + width/2
        if i % 2 == 1:
            box(run-gap/2, y0-23, width+gap, 16*pitch+46, "#F5F8FA", 4)
        t(centers[i], 153, i, 20, INK, "b", "middle")
        run += width+gap

    def xpos(s, i, bp):
        return centers[i] + scale * (bp - lengths[s, i]/2)

    for i, (x, name) in enumerate(((36, "Same number, forward"), (431, "Same number, reverse"),
                                    (818, "Different numbers, forward"), (1230, "Different numbers, reverse"))):
        box(x, 84, 26, 14, colors[i], 2)
        t(x+36, 98, f'{name}  ({meta["classes"][CLASSES[i]]:,})', 19, TEXT)
    width = 50_000_000 * scale
    t(W-50-width, 98, "50 Mb", 19, INK, "b", "end")
    box(W-36-width, 90, width, 2, INK)
    for x in [W-36-width, W-36]:
        box(x-1, 84, 2, 14, INK)
    box(36, 120, W-72, 1.5, RULE)
    t(36, 153, "Species and material", 19, INK, "b")
    for x, title in ((1880, "Shown / total"), (1949, "Rev."), (2012, "Diff.")):
        t(x, 153, title, 17, INK, "b", "end")
    by_pair = defaultdict(list)
    for r in shown:
        src = r["assembly_a"], r["assembly_b"]
        by_pair[src if src in ADJ else src[::-1]].append(r)
    geometry = hashlib.sha256()
    for k, (upper, lower) in enumerate(ADJ):
        y = y0 + k * pitch
        stat = stats.get((upper, lower))
        if not stat:
            t((x0+x1)/2, y+pitch/2+7, "Comparison unavailable", 20, RUST, "b", "middle")
            t(2012, y+pitch/2+7, "Missing", 18, RUST, "b", "end")
            continue
        rows = by_pair[upper, lower]
        rev = sum(r["strand"] == "-" for r in rows)
        diff = sum(r["seq_a"] != r["seq_b"] for r in rows)
        for x, value in [(1880, f'{len(rows):,} / {stat["blocks"]:,}'), (1949, rev), (2012, diff)]:
            t(x, y+pitch/2+6, value, 18, INK if x == 1880 else TEXT, "", "end")
        box(1772, y+pitch-1, 240, 1, RULE)
        top, bottom = y+6, y+pitch-6
        m1, m2 = top+(bottom-top)*0.45, bottom-(bottom-top)*0.45
        for r in sorted(rows, key=lambda z: (category(z), -z["aligned_bp"], z["row_id"])):
            side, other = ("a", "b") if upper == r["assembly_a"] else ("b", "a")
            i, j = r["seq_"+side], r["seq_"+other]
            a, b = r["start_"+side], r["end_"+side]
            c, d = r["start_"+other], r["end_"+other]
            xa, xb = xpos(upper, i, a-1), xpos(upper, i, b)
            xc, xd = xpos(lower, j, c-1), xpos(lower, j, d)
            reverse = r["strand"] == "-"
            if reverse:
                xc, xd = xd, xc

            def point(*coords):
                return " ".join(map(fmt, coords))

            path = (f"M{point(xa,top)}L{point(xb,top)}C{point(xb,m1,xd,m2,xd,bottom)}"
                    f"L{point(xc,bottom)}C{point(xc,m2,xa,m1,xa,top)}Z")
            tip = (f'{upper} chr{i} {a:,}-{b:,} / {lower} chr{j} {c:,}-{d:,} ({r["strand"]})'
                   f' / {r["aligned_bp"]:,} aligned bp on {r["assembly_a"]} / {r["identity_pct"]:.2f}% identity')
            category_id = category(r)
            color = colors[category_id]
            alpha = (0.53, 0.68, 0.49, 0.65)[category_id]
            edge = (0.30, 0.74, 0.66, 0.76)[category_id]
            g.items.append(f'<path d="{path}" fill="{color}" fill-opacity="{alpha}" stroke="{color}" '
                           f'stroke-opacity="0.64" stroke-width="{edge}"><title>{html.escape(tip)}</title></path>')
            geometry.update((path + "|" + tip + "\n").encode())
    for k, s in enumerate(IDS):
        species, material, genome = INFO[s]
        y = y0 + k * pitch
        t(36, y-2, species, 23, INK, "i")
        t(36, y+22, f"{material}   /   {totals[s]/1e6:.1f} Mb", 16, TEXT)
        for i in CHRS:
            length = lengths[s, i]
            box(xpos(s, i, 0), y-7, scale*length, 14, bar, 2.6, f"{s} chr{i}  /  {length:,} bp")
    box(36, 1729, W-72, 1.5, RULE)
    t(36, 1760, "Each ribbon spans a block with at least 250,000 aligned reference bases. Block spans may include unaligned gaps.", 19)
    t(36, 1789, "Rev. counts reverse blocks and Diff. counts links between different chromosome numbers among the displayed blocks. A reverse link alone does not establish an inversion.", 18)
    t(2012, 1760, f'{meta["adjacent_blocks"]:,} adjacent blocks before display filtering', 18, bar, "b", "end")
    return g.xml(), geometry.hexdigest()


def tint(v, lo, dark, light):
    """Linear interpolation in sRGB with a contrast-aware text color."""
    f = max(0, min(1, (v-lo)/(100-lo)))
    rgb = [round(f*int(dark[i:i+2], 16) + (1-f)*int(light[i:i+2], 16)) for i in (1, 3, 5)]
    lum = sum(w * ((x/255/12.92) if x/255 <= .04045 else ((x/255+.055)/1.055)**2.4)
              for w, x in zip((.2126, .7152, .0722), rgb))
    return "#" + "".join(f"{v:02x}" for v in rgb), ("#FFFFFF" if lum < .193 else "#0D2333")


def heatmap(stats, meta):
    w, h, x0, y0, c = 1870, 1336, 326, 158, 62
    title = "Pairwise coverage and alignment identity"
    g = Figure(w, h, title)
    box, t = g.box, g.text
    t(36, 56, title, 37, INK, "b")
    t(36, 94, "Twelve nuclear chromosomes per assembly. Each comparison contributes one value to each triangle.", 20)
    t(w-36, 53, f'{len(stats)} of 136 pairs     /     {meta["blocks"]:,} blocks', 23, INK, "b", "end")
    box(36, 111, w-72, 1.5, RULE)
    t(36, 143, "Species", 18, INK, "b")
    t(308, 143, "ID", 17, INK, "b", "end")
    lows = max(0, min(60, 10*math.floor(min(r["identity_pct"] for r in stats.values()) / 10)))
    cold, warm = (0, "#174D7B", "#EFF6FC"), (lows, "#9A411C", "#FFF3E3")
    for i, a in enumerate(IDS):
        y = y0 + i*c
        t(x0+(i+.5)*c, 143, a, 15, INK, "b", "middle")
        t(36, y+38, INFO[a][0], 19, INK, "i")
        t(308, y+37, a, 16, TEXT, "b", "end")
        if i < len(IDS)-1:
            box(36, y+c-.5, 273, 1, RULE if INFO[a][0] != INFO[IDS[i+1]][0] else FAINT)
        for j, b in enumerate(IDS):
            x = x0 + j*c
            key = (a, b) if i < j else (b, a)
            bg, fg, number, tip = "#F2F5F6", TEXT, "", ""
            if i != j and key not in stats:
                number, tip = "NA", "Comparison unavailable"
            elif i != j:
                row = stats[key]
                metric = "mean_coverage_pct" if i < j else "identity_pct"
                value = row[metric]
                bg, fg = tint(value, *(cold if i < j else warm))
                number = f"{value:.1f}"
                tip = f"{a} / {b}   {metric} = {value:.4f}%"
            box(x+1, y+1, c-2, c-2, bg, 1.5, tip)
            if number:
                t(x+c/2, y+c/2+6, number, 17, fg, "", "middle")
    side, right, span = 1430, w-36, w-36-1430
    for y, name, ramp, note in [
        (185, "Mean coverage (%)", cold,
         ("Upper triangle", "Mean of the two chromosome coverage", "fractions after merging overlaps.")),
        (466, "Alignment identity (%)", warm,
         ("Lower triangle", "Mean identity of retained alignments,", "weighted by reference span."))]:
        t(side, y, name, 24, ramp[1], "b")
        t(side, y+34, note[0], 18, INK, "b")
        for i in range(100):
            bg, _ = tint(ramp[0] + (100-ramp[0])*i/99, *ramp)
            box(side+span*i/100, y+58, span/100+.2, 19, bg)
        for i in range(5):
            tick = ramp[0] + (100-ramp[0])*i/4
            t(side+span*i/4, y+102, f"{tick:g}", 16, TEXT, "", "start" if i == 0 else "end" if i == 4 else "middle")
        t(side, y+143, note[1], 18)
        t(side, y+169, note[2], 18)
    box(side, 718, span, 1.5, RULE)
    t(side, 760, "Median across pairs (%)", 24, INK, "b")
    for x, s, color in [(side, "Group", TEXT), (right-146, "n", TEXT), (right-69, "Cover", BLUE), (right, "Ident.", RUST)]:
        t(x, 806, s, 17, color, "b", "start" if x == side else "end")
    for i, (name, row) in enumerate(meta["group_medians"].items()):
        y = 856 + i*52
        box(side, y-34, span, 1, RULE)
        t(side, y, name, 17, INK)
        t(right-146, y, row["n"], 17, TEXT, "", "end")
        for x, field, col in [(right-69, "mean_coverage_pct", BLUE), (right, "identity_pct", RUST)]:
            label = f"{row[field]:.1f}" if row["n"] else "NA"
            t(x, y, label, 17, col, "b", "end")
    box(side, 1085, span, 1.5, RULE)
    t(side, 1122, "AA includes the first 12 assemblies.", 18)
    t(side, 1153, "Leersia perrieri is the outgroup.", 18)
    t(side, 1184, "Self-comparisons are omitted.", 18)
    box(36, 1245, w-72, 1.5, RULE)
    t(36, 1281, "Both metrics use the full set of one-to-one filtered alignments, before applying the block display threshold. Low coverage can accompany high identity.", 19)
    t(36, 1310, "The rows follow the synteny figure. Repeated species names indicate distinct materials. Percentages are rounded to one decimal place.", 18)
    return g.xml()


def portable_pdf(root, pdf):
    """Render only the SVG primitives used here when librsvg is not available."""
    from reportlab.pdfgen import canvas
    from reportlab.lib.colors import HexColor
    width, height = int(root.attrib["width"]), int(root.attrib["height"])
    scale = 612 / width
    c = canvas.Canvas(str(pdf), pagesize=(612, height*scale), invariant=True)
    c.setTitle(root[0].text)
    c.scale(scale, scale)
    for el in root:
        tag = el.tag.split("}")[-1]
        a = el.attrib
        if tag == "title":
            continue
        c.saveState()
        c.setFillColor(HexColor(a["fill"]))
        if tag == "text":
            font = "Helvetica" + {("400", "normal"): "", ("700", "normal"): "-Bold",
                                  ("400", "italic"): "-Oblique", ("700", "italic"): "-BoldOblique"}[
                                      a["font-weight"], a["font-style"]]
            c.setFont(font, float(a["font-size"]))
            draw = {"start": c.drawString, "middle": c.drawCentredString, "end": c.drawRightString}[a["text-anchor"]]
            draw(float(a["x"]), height-float(a["y"]), el.text or "")
        elif tag == "rect":
            x, y, w, h, radius = [float(a[k]) for k in ("x", "y", "width", "height", "rx")]
            c.roundRect(x, height-y-h, w, h, min(radius, w/2, h/2), stroke=0, fill=1)
        else:
            must(tag == "path", "Unsupported vector primitive")
            c.setFillAlpha(float(a["fill-opacity"]))
            c.setStrokeColor(HexColor(a["stroke"]))
            c.setStrokeAlpha(float(a["stroke-opacity"]))
            c.setLineWidth(float(a["stroke-width"]))
            p = c.beginPath()
            for cmd, coords in re.findall(r"([MLC])([0-9. ]+)", a["d"]):
                values = list(map(float, coords.split()))
                values[1::2] = [height-y for y in values[1::2]]
                {"M": p.moveTo, "L": p.lineTo, "C": p.curveTo}[cmd](*values)
            p.close()
            c.drawPath(p, stroke=1, fill=1)
        c.restoreState()
    c.showPage()
    c.save()


def publish(out, name, xml, svg_only):
    root = ET.fromstring(xml)
    svg, pdf, png = [out / (name + "." + ext) for ext in ("svg", "pdf", "png")]
    svg.write_bytes(xml.encode())
    if svg_only:
        return
    if shutil.which("rsvg-convert"):
        for f, width in [(pdf, "816"), (png, "3264")]:
            subprocess.run(["rsvg-convert", "-f", f.suffix[1:], "-w", width, "-o", str(f), str(svg)], check=True)
    else:
        portable_pdf(root, pdf)
        subprocess.run(["pdftoppm", "-png", "-singlefile", "-scale-to", "3264",
                        str(pdf), str(out / name)], check=True)
    must(pdf.stat().st_size > 2000 and png.stat().st_size > 5000, f"Incomplete rendering of {name}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--base", type=Path, default=Path("."))
    ap.add_argument("--out", type=Path, default=Path("results"))
    ap.add_argument("--from-log", type=Path)
    ap.add_argument("--svg-only", action="store_true")
    ap.add_argument("--allow-partial", action="store_true")
    ap.add_argument("--quiet", action="store_true", help="Omit per-record log lines")
    args = ap.parse_args()
    lengths, totals, stats, all_rows, shown, missing = load_data(args.base, args.from_log, args.allow_partial)
    meta = summarize(lengths, totals, stats, shown, missing)
    out = args.out
    out.mkdir(exist_ok=True, parents=True)
    write_table(out / "chromosomes.tsv", [dict(id=s, chromosome=i, length=lengths[s, i]) for s in IDS for i in CHRS])
    write_table(out / "assemblies.tsv", [dict(id=s, species=INFO[s][0], material=INFO[s][1],
                group=INFO[s][2], nuclear_bp=totals[s]) for s in IDS])
    write_table(out / "pairs.tsv", stats.values())
    if not args.from_log:
        write_table(out / "blocks.tsv", all_rows, BLOCK_KEYS)
    write_table(out / "displayed_blocks.tsv", shown, BLOCK_KEYS)
    for field in ("identity_pct", "mean_coverage_pct"):
        matrix = {a: {"id": a, **dict.fromkeys(IDS, "NA")} for a in IDS}
        for (a, b), row in stats.items():
            matrix[a][b] = matrix[b][a] = row[field]
        write_table(out / (field + ".tsv"), matrix.values())
    if not args.quiet:
        for s in IDS:
            for i in CHRS:
                logline("CHR", [s, i, lengths[s, i]])
        for r in stats.values():
            logline("PAIR", r)
        for b in shown:
            logline("BLOCK", [b[k] for k in BLOCK_KEYS])
    for key in COLORS:
        xml, digest = ribbons(key, lengths, totals, stats, shown, meta)
        must(meta.setdefault("geometry_sha256", digest) == digest, "Palette altered input coordinates")
        must(xml.count("<path ") == len(shown), f"{key} path count mismatch")
        publish(out, "Rice17-" + key, xml, args.svg_only)
    publish(out, "Rice17-heatmap", heatmap(stats, meta), args.svg_only)
    if args.from_log:
        must(replay(args.from_log)["SUMMARY"][0] == meta, "Replayed figures disagree with archived summary")
    logline("SUMMARY", meta)
    (out / "summary.json").write_text(json.dumps(meta, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    (out / "FIGURES.md").write_text(
        "# Oryzeae whole-genome comparisons\n\n"
        f"{len(stats)} of 136 assembly pairs were available. See summary.json for any missing pairs. "
        "Each assembly contributes its 12 numbered nuclear chromosomes. "
        "Omey denotes Oryza meyeriana var. indandamanica IRGC 106473. "
        "The row order is for comparison and does not imply a species tree.\n\n"
        "## All-pairs heatmap\n\n"
        "One reference direction was run per unordered pair. In pairs.tsv the original reference is assembly_a. "
        "The upper triangle is the arithmetic mean of the two percentages of bases covered by retained alignments, "
        "counting each covered base once on each side. The lower triangle is mean alignment identity weighted "
        "by reference span. These estimates describe aligned intervals. Each diagonal cell is untested.\n\n"
        "## Synteny ribbons\n\n"
        "The six colorways share a single geometry. Only adjacent pairs contribute ribbons. "
        "The plotting cutoff of 250,000 bp applies to the summed lengths of aligned reference intervals "
        "within each block, including possible overlaps. The ribbon outline spans the block endpoints. "
        "Intervals in displayed_blocks.tsv are 1-based, inclusive and retain the original reference direction. "
        "row_id is the 1-based data row in the original pair table. If rows are reversed in the figure, "
        "the upper and lower intervals are swapped and the relative strand is preserved. "
        "Equal chromosome numbers alone do not establish orthology. A reverse alignment is insufficient "
        "to infer an inversion.\n", encoding="utf-8")


if __name__ == "__main__":
    main()

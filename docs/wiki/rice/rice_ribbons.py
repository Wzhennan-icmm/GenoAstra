#!/usr/bin/env python3
"""Redraw the rice Wiki figures with Python 3.9+ and the adjacent Rice-data.zip.
SVG uses only the standard library. --publish adds PNG and PDF via rsvg-convert.
"""
import argparse
import csv
import hashlib
import html
import io
import subprocess
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "palettes"
# Same label + / -, other label + / -, chromosome bar. First four follow mumsyn.py.
COLORS = {"classic": ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#273F62"],
          "estuary": ["#628CB1", "#D58A42", "#488F86", "#AD5266", "#294863"],
          "meadow": ["#479887", "#E59B57", "#607FAC", "#AE526B", "#245B56"],
          "dusk": ["#8978B8", "#D3A135", "#4D92A1", "#BE5866", "#494267"],
          "clay": ["#C57965", "#38869C", "#8D8850", "#775795", "#653F3C"],
          "accessible": ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#263B50"]}
NAMES = {"estuary": "Estuary", "meadow": "Meadow", "dusk": "Dusk", "clay": "Clay",
         "accessible": "Blue & vermilion", "classic": "Classic"}
INK, TEXT = "#183447", "#465F72"
SOURCE_SHA = "e5fafc115cbccf57f38f011d5cb8b17d50f448e8a32f01103880b554739c6445"


def rows(z, file):
    with z.open(file) as f:
        return list(csv.DictReader(io.TextIOWrapper(f, encoding="utf-8-sig"), delimiter="\t"))


def data():
    file = ROOT / "Rice-data.zip"
    assert hashlib.sha256(file.read_bytes()).hexdigest() == SOURCE_SHA
    with ZipFile(file) as z:
        names = {r["id"]: r["species"] for r in rows(z, "assemblies/baseline_11.tsv")}
        lengths = {(r["assembly"], int(r["chromosome"])): int(r["length"])
                   for r in rows(z, "synteny/chromosomes.tsv")}
        shown = rows(z, "synteny/displayed_blocks.tsv")
        pairs = list(zip(names, list(names)[1:]))
        totals = Counter()
        selected = []
        for row in rows(z, "synteny/blocks.tsv"):
            key = row["assembly_a"], row["assembly_b"]
            if key in pairs:
                totals[key] += 1
                if int(row["aligned_bp"]) >= 250000:
                    selected.append(row)
        assert Counter(tuple(r.values()) for r in selected) == Counter(tuple(r.values()) for r in shown)
    assert len(names) == 11 and len(lengths) == 132 and sum(totals.values()) == 2939
    by_pair = defaultdict(list)
    for row in shown:
        by_pair[row["assembly_a"], row["assembly_b"]].append(row)
    assert [len(by_pair[p]) for p in pairs] == [14, 151, 141, 43, 93, 166, 126, 88, 32, 28]
    counts = Counter(group(row) for row in shown)
    assert [counts[i] for i in range(4)] == [773, 14, 46, 49]
    return names, lengths, totals, by_pair


def group(r):
    return 2 * (r["seq_a"] != r["seq_b"]) + (r["strand"] == "-")


def n(x):
    return f"{x:.3f}".rstrip("0").rstrip(".")


def svg(w, h, title):
    return [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" '
            'font-family="Liberation Sans, Arial, sans-serif" role="img">',
            f'<title>{html.escape(title)}</title><rect width="100%" height="100%" fill="white"/>']


def label(x, y, s, size=18, color=TEXT, bold=False, anchor="start", italic=False):
    return (f'<text x="{n(x)}" y="{n(y)}" fill="{color}" font-size="{size}" text-anchor="{anchor}" '
            f'font-weight="{700 if bold else 400}" font-style="{"italic" if italic else "normal"}">'
            f'{html.escape(str(s))}</text>')


def box(x, y, w, h, fill, radius=0, tip=""):
    return (f'<rect x="{n(x)}" y="{n(y)}" width="{n(w)}" height="{n(h)}" fill="{fill}" rx="{radius}">'
            + (f'<title>{html.escape(tip)}</title>' if tip else '') + '</rect>')


def drawing(dataset, key):
    names, lengths, totals, by_pair = dataset
    colors = COLORS[key]
    bar = colors[-1]
    ids = range(1, 13)
    columns = {i: max(lengths[s, i] for s in names) for i in ids}
    scale = (1514 - 285 - 11 * 13) / sum(columns.values())
    starts, x = {}, 285
    for i, length in columns.items():
        starts[i] = x
        x += length * scale + 13

    def at(s, i, offset=0):
        return starts[i] + scale * ((columns[i] - lengths[s, i]) / 2 + offset)

    title = "Chromosome synteny across Oryzeae"
    page = svg(1750, 1312, title)
    page += [label(28, 43, title, 32, INK, True),
             label(1722, 41, f"{key.upper()}    /    10 comparisons    /    882 blocks", 21, bar, True, "end")]
    for j, (left, name) in enumerate([(28, "Same chromosome number, forward"), (427, "Same number, reverse"),
                                      (736, "Different numbers, forward"), (1094, "Different numbers, reverse")]):
        page += [box(left, 68, 25, 12, colors[j], 2), label(left+35, 80, name)]
    sb = 20000000 * scale
    page += [label(1710-sb, 80, "20 Mb", 18, INK, True, "end"), box(1722-sb, 73, sb, 2, INK),
             box(1721-sb, 68, 2, 12, INK), box(1721, 68, 2, 12, INK), box(28, 98, 1694, 1.5, "#D7E2E8"),
             label(28, 125, "Species", 19, INK, True), label(1615, 125, "Shown / total", 17, INK, True, "end"),
             label(1722, 125, "Reverse", 17, INK, True, "end")]
    art, geom = [], []
    for i in ids:
        length = columns[i]*scale
        page.append(label(starts[i]+length/2, 125, i, 18, INK, True, "middle"))
        if i % 2:
            art.append(box(starts[i]-6.5, 134, length+13, 1097, "#F6F7F9", 3))
    for s, t in zip(names, list(names)[1:]):
        y = 159 + 105 * list(names).index(s)
        blocks = by_pair[s, t]
        rev = sum(r["strand"] == "-" for r in blocks)
        page += [label(1615, y+59.5, f"{len(blocks)} / {totals[s,t]}", 19, INK, False, "end"),
                 label(1722, y+59.5, rev, 19, bar if rev else TEXT, True, "end")]
        top, bot = y+6.6, y+98.4
        m1, m2 = top+(bot-top)*0.46, bot-(bot-top)*0.46
        for r in sorted(blocks, key=lambda v: (group(v), -int(v["aligned_bp"]))):
            i, j = int(r["seq_a"]), int(r["seq_b"])
            a, b, c, d = [int(r[k]) for k in ("start_a", "end_a", "start_b", "end_b")]
            xa, xb = at(s, i, a-1), at(s, i, b)
            xc, xd = at(t, j, c-1), at(t, j, d)
            rev = r["strand"] == "-"
            if rev:
                xc, xd = xd, xc
            def pt(*p):
                return " ".join(map(n, p))
            path = (f"M{pt(xa,top)}L{pt(xb,top)}C{pt(xb,m1,xd,m2,xd,bot)}"
                    f"L{pt(xc,bot)}C{pt(xc,m2,xa,m1,xa,top)}Z")
            tip = (f'{s} chr{i} {a:,}–{b:,} | {t} chr{j} {c:,}–{d:,} ({r["strand"]})'
                   f' | {int(r["alignments"]):,} alignments | {int(r["aligned_bp"]):,} bp | '
                   f'{float(r["identity_pct"]):.2f}% identity')
            color = colors[group(r)]
            alpha, edge = (0.64 if rev else 0.48 if i != j else 0.53), (0.78 if rev or i != j else 0.32)
            art.append(f'<path d="{path}" fill="{color}" fill-opacity="{alpha}" stroke="{color}" '
                       f'stroke-width="{edge}" stroke-opacity="0.62"><title>{html.escape(tip)}</title></path>')
            geom.append((path, tip))
    for k, s in enumerate(names):
        y = 159+105*k
        length = sum(lengths[s, i] for i in ids)
        page += [label(28, y-2, names[s], 22, INK, italic=True), label(28, y+22, f"{s}   /   {length/1e6:.1f} Mb", 17)]
        for i in ids:
            art.append(box(at(s,i), y-7, scale*lengths[s,i], 14, bar, 3, f"{s} chr{i} | {lengths[s,i]:,} bp"))
    page.extend(art)
    page += [box(28, 1249, 1694, 1.5, "#D7E2E8"),
             label(28, 1277, "Displayed blocks have at least 250,000 aligned reference bases (summed lengths). Ribbons can span unaligned gaps."),
             label(1722, 1277, "63 reverse blocks shown", 18, bar, True, "end"),
             label(28, 1300, "Lengths are drawn at the same scale in every row. Reverse orientation alone does not establish an inversion.", 17),
             "</svg>"]
    return "\n".join(page), "\n".join(art), geom, starts[7]-7


def gallery(details, right):
    page = svg(1352, 1040, "Synteny ribbon palettes")
    page += [label(30, 44, "Oryza   /   Synteny ribbon palettes", 32, INK, True),
             label(30, 76, "Same genomic intervals in every panel. Detail from O. rufipogon to O. glaberrima, chromosomes 1 to 6."),
             label(1156, 43, "GENOASTRA", 19, TEXT, True)]
    for i, key in enumerate(NAMES):
        x, y = 30+(i%2)*656, 106+(i//2)*304
        page += [box(x, y, 634, 1, "#D5DDE4"), label(x, y+34, NAMES[key], 24, COLORS[key][-1], True),
                 label(x+630, y+33, "--ribbon-palette "+key, 17, TEXT, anchor="end")]
        for j, desc in enumerate(("Same / +", "Same / -", "Different / +", "Different / -")):
            page += [box(x+157*j, y+53, 21, 12, COLORS[key][j]), label(x+29+157*j, y+65, desc, 15)]
        page.append(f'<svg x="{x}" y="{y+85}" width="634" height="190" viewBox="278 257 {n(right-278)} 329" '
                    f'overflow="hidden" preserveAspectRatio="none">{details[key]}</svg>')
    page += [label(30, 1020, "Same and different refer to chromosome numbers.  + and - indicate forward and reverse orientations.", 16), "</svg>"]
    return "\n".join(page)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--publish", action="store_true", help="also generate PNGs, PDFs and archive")
    args = parser.parse_args()
    dataset = data()
    OUT.mkdir(exist_ok=True)
    details, reference = {}, None
    for key in NAMES:
        full, detail, geom, x = drawing(dataset, key)
        if reference is None:
            reference = geom
        assert geom == reference and len(geom) == 882
        details[key] = detail
        (OUT / f"Rice-{key}.svg").write_text(full, encoding="utf-8")
    (OUT / "Rice-gallery.svg").write_text(gallery(details, x), encoding="utf-8")
    print("Verified 882 matching paths and labels in 6 palettes. Per-class counts: 773, 14, 46, 49.")
    if not args.publish:
        return
    for key in list(NAMES)+["gallery"]:
        src = OUT / f"Rice-{key}.svg"
        for fmt in ("pdf", "png"):
            if key == "gallery" and fmt == "pdf":
                continue
            dst = src.with_suffix("."+fmt)
            subprocess.run(["rsvg-convert", "-w", "2028" if key == "gallery" else "2100", "-f", fmt,
                            "-o", str(dst), str(src)], check=True)
            assert dst.stat().st_size > 10000
    with ZipFile(OUT/"Rice-palettes.zip", "w", ZIP_DEFLATED) as z:
        for key in NAMES:
            for suffix in ("pdf", "svg"):
                src = OUT / f"Rice-{key}.{suffix}"
                z.write(src, src.name)
        z.write(Path(__file__), "rice_ribbons.py")
    print("Vector bundle SHA-256", hashlib.sha256((OUT/"Rice-palettes.zip").read_bytes()).hexdigest())


if __name__ == "__main__":
    main()

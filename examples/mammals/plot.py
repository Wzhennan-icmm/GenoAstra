#!/usr/bin/env python3
"""Replot the example with the GenoAstra source tree and the Python standard library."""
import argparse
import csv
from pathlib import Path
import sys
from types import SimpleNamespace
import xml.etree.ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import mumsyn as ga

ORDER = ["rheMac10", "gorGor6", "panTro6", "hg38", "mm39"]
SPECIES = ["Rhesus macaque", "Gorilla", "Chimpanzee", "Human", "Mouse"]
S = dict(zip(ORDER, SPECIES))
COLORS = [
    "#008581", "#da7140", "#477ab5", "#9973b5", "#c7972e", "#41957a", "#ca5d77",
    "#5489bc", "#87a543", "#af694f", "#4d9ea7", "#94669a", "#d59651", "#5479a3",
    "#57a172", "#cf6c5f", "#8c86c4", "#9b9727", "#388fa3", "#b95c83", "#446492",
]
INK, SUB = "#172d44", "#485e72"
NS = "{http://www.w3.org/2000/svg}"
ET.register_namespace("", NS[1:-1])


def read_tables(folder):
    sizes = {db: {} for db in ORDER}
    with (folder / "chromosomes.tsv").open() as file:
        for row in csv.DictReader(file, delimiter="\t"):
            sizes[row["assembly"]][row["chromosome"]] = int(row["bp"])
    results = {}
    with (folder / "blocks.tsv").open() as file:
        for row in csv.DictReader(file, delimiter="\t"):
            a, b = row.pop("target"), row.pop("query")
            for key in ("rs", "re", "qs", "qe", "n", "aligned"):
                row[key] = int(row[key])
            row["idy"] = float(row["idy"])
            assert row["strand"] in ("+", "-")
            assert 1 <= row["rs"] <= row["re"] <= sizes[a][row["r"]]
            assert 1 <= row["qs"] <= row["qe"] <= sizes[b][row["q"]]
            results.setdefault(a + "__" + b, {"blocks": []})["blocks"].append(row)
    return sizes, results


class CenteredTrack(ga.Track):
    """Use a single physical scale with each row centered on the plotting area."""
    def layout(self, left, width, gap, scale=None):
        extra = width - (len(self.chroms) - 1) * gap - self.total() * scale
        super().layout(left + extra / 2, width, gap, scale)


def annotate(file, tracks, total, args, detail):
    # Keep the native ribbon paths unchanged. Replace the eight-color legend
    # and abbreviate chromosome labels to fit the smallest chromosome bars.
    root = ET.parse(file).getroot()
    ribbons = root.find(NS + "g")
    assert ribbons.get("id") == "ribbons" and len(ribbons) == total
    for elem in list(root):
        if elem.tag == NS + "text" or elem.tag == NS + "line":
            root.remove(elem)
    width, height = args.width + 80, int(root.get("height")) + 28
    root.set("width", str(width))
    root.set("height", str(height))
    root.set("viewBox", f"0 0 {width} {height}")
    root.set("font-family", "Arial, Helvetica, sans-serif")
    root.find(NS + "title").text = args.title
    root.find(NS + "rect").set("fill", "white")
    bars = root.findall(NS + "rect")[1:]
    for el in [ribbons] + bars:
        el.set("transform", "translate(80,28)")
    for bar in bars:
        bar.set("fill", INK)
        bar.set("stroke", INK)
    for link in ribbons:
        tip = link.find(NS + "title")
        tip.text = tip.text.replace(" ? ", " ↔ ").replace("inverted", "reverse").replace("collinear", "forward")
        if "mm39 " in tip.text and link.get("stroke"):
            link.set("stroke-width", "0.5")

    def label(x, y, value, size, color=INK, bold=False, align="start"):
        el = ET.SubElement(root, NS + "text", x=f"{x:.2f}", y=f"{y:.2f}", fill=color)
        el.set("font-size", str(size))
        el.set("text-anchor", align)
        if bold:
            el.set("font-weight", "bold")
        el.text = value

    label(24, 36, args.title, 26, bold=True)
    label(width - 40, 35, "GenoAstra", 21, "#00746e", True, "end")
    note = ("Gorilla chromosomes 2A and 2B" if detail else "Rhesus macaque chromosomes")
    label(24, 65, note + " set the ribbon colors. Outlines mark reverse-oriented blocks.", 16, SUB)
    label(width - 40, 65, f"{total:,} synteny blocks", 16, SUB, False, "end")
    assert len(bars) == sum(len(t.chroms) for t in tracks)
    for i, track in enumerate(tracks):
        y = 98 + args.track_gap * i
        label(24, y + 6, S[track.name], 18, bold=True)
        label(24, y + 26, track.name + "   " + ga.fmt_bp(track.total()), 14, SUB)
        for chrom in track.chroms:
            w = track.lens[chrom] * track.scale
            pos = 80 + track.x0[chrom] + w / 2
            name = chrom.removeprefix("chr")
            label(pos, y + 13, name, 10 if w < 18 else 13, "white", True, "middle")
    y = height - 25
    label(24, y + 4, "Each ribbon links a pair of block spans, including gaps between aligned segments.", 15, SUB)
    unit = 20 if detail else 200
    x = width - 40 - track.scale * unit * 1e6
    label(x - 12, y + 4, f"{unit} Mb", 15, SUB, False, "end")
    ET.SubElement(root, NS + "path", d=f"M{x:.2f} {y-4}v8m0 -4H{width-40}m0 -4v8",
                  fill="none", stroke=INK, **{"stroke-width": "2"})
    file.write_bytes(ET.tostring(root, encoding="utf-8", xml_declaration=True))


def draw(folder, sizes, results, detail=False):
    order = ORDER[1:4] if detail else ORDER
    subset = {"hg38": ["chr2"], "panTro6": ["chr2A", "chr2B"], "gorGor6": ["chr2A", "chr2B"]}
    tracks = [CenteredTrack({"name": db, "seqs": list(sizes[db].items())},
                            subset[db] if detail else sizes[db]) for db in order]
    if not detail:
        # Keep human and the two African apes in chromosome order.
        # Reorder only the outer tracks, without flipping any sequence.
        layout = SimpleNamespace(reorder="auto", orient="none")
        ga.auto_orient_order([tracks[1], tracks[0]], results, layout)
        ga.auto_orient_order([tracks[-2], tracks[-1]], results, layout)
    expected = 0
    for upper, lower in zip(tracks, tracks[1:]):
        hits = [b for b in ga.oriented_blocks(results, upper.name, lower.name)
                if b["r"] in upper.chroms and b["q"] in lower.chroms]
        if not hits:
            raise ValueError(f"No synteny between {upper.name} and {lower.name}")
        if detail:
            assert set(upper.chroms) == {b["r"] for b in hits}
            assert set(lower.chroms) == {b["q"] for b in hits}
        expected += len(hits)
    args = SimpleNamespace(
        width=1140 if detail else 1620, track_gap=134 if detail else 165,
        chrom_gap=24 if detail else 6, same_scale=True, color_by="chrom",
        ribbon_opacity=0.68 if detail else 0.66, highlight=[],
        title="Human chromosome 2 and its counterparts in two apes" if detail else
              "Chromosome synteny across five mammals")
    ga.SERIES = COLORS
    ga.INK2 = "#35465b"
    ga.OTHER = "#b5c1c8"
    file = folder / ("chr2.svg" if detail else "synteny.svg")
    n = ga.plot_karyotype(str(file), tracks, results, args)
    assert n == expected
    annotate(file, tracks, n, args, detail)
    print(file, n, "ribbons")
    if not detail:
        ga.export_jcvi(str(folder), tracks, results)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tables", type=Path, default=Path(__file__).resolve().parent / "tables")
    p.add_argument("--out", type=Path, default=Path("mammal-plots"))
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    sizes, results = read_tables(args.tables)
    draw(args.out, sizes, results)
    draw(args.out, sizes, results, True)


if __name__ == "__main__":
    main()

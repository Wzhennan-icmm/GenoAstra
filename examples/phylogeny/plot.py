#!/usr/bin/env python3
"""Draw the published five-species topology and chromosome tracks from the result tables."""
import csv
from collections import Counter
from pathlib import Path
from xml.sax.saxutils import escape

HERE = Path(__file__).resolve().parent
SPECIES = ["hg38", "panTro6", "gorGor6", "rheMac10", "mm39"]
NAMES = ["Human", "Chimpanzee", "Gorilla", "Rhesus macaque", "Mouse"]
INK, DIM, BLUE, ORANGE = "#102d45", "#486276", "#116c89", "#c24c18"


def read(name):
    with (HERE / "tables" / name).open(encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def figure():
    spans = read("strict-intervals.tsv")
    lengths = {r["assembly"]: int(r["chrX_bp"]) for r in read("assemblies.tsv")}
    flagged = {r["locus"] for r in read("screen.tsv") if int(r["searches_with_other_80_80"]) > 0}
    assert len(flagged) == 3
    highlight = "#9c2458"
    trees = read("strict-trees.tsv")
    assert len(trees) == 2 and all(t["RF_bpp"] == "0" for t in trees)
    # The drawing below is specific to this rooted topology. Refuse other trees.
    import re
    bare = re.sub(r":[0-9.eE+-]+|(?<=\))[0-9.]+", "", trees[1]["newick"])
    assert bare == "((((hg38,panTro6),gorGor6),rheMac10),mm39);"
    assert Counter(r["assembly"] for r in spans) == {name: 50 for name in SPECIES}
    assert len({(r["locus"], r["assembly"]) for r in spans}) == 250
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="414" viewBox="0 0 1120 414" role="img" aria-labelledby="title desc">',
           '<title id="title">Shared loci on five mammalian X chromosomes</title>',
           '<desc id="desc">IQ-TREE and BPP agree on the unrooted topology. Human and chimpanzee group together, then gorilla, rhesus macaque and mouse. Each track marks 50 intervals at their original positions. Diamonds flag loci 7, 25 and 46 with additional long matches in the whole-genome screen.</desc>',
           '<rect width="1120" height="414" fill="#ffffff"/>',
           '<g font-family="Arial, Helvetica, sans-serif">']
    add = svg.append

    def label(x, y, s, size=16, color=INK, weight=400, anchor="start"):
        add(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{anchor}">{escape(str(s))}</text>')

    def pos(bp):
        return 382 + 685 * bp / 170000000

    label(24, 34, "Shared loci on chromosome X", 25, INK, 700)
    label(1094, 32, "50 loci   /   5 assemblies   /   250 sequences", 18, BLUE, 600, "end")
    add('<path d="M24 52H1096" stroke="#cddbe4"/>')
    label(24, 80, "Tree topology", 17, DIM, 600)
    label(382, 80, "Genomic position (Mb)", 17, DIM, 600)
    add(f'<path d="M754 68l6 6-6 6-6-6Z" fill="{highlight}"/>')
    label(770, 80, "Extra hit in at least one assembly", 17, highlight, 600)
    y = [123, 175, 227, 279, 331]
    for mb in range(0, 161, 20):
        x = round(pos(mb * 1000000), 2)
        add(f'<path d="M{x} 99V350" stroke="#dce5ea" stroke-dasharray="3 4"/>')
        label(x, 369, mb, 15, DIM, anchor="middle")
    # The tree is a cladogram rooted for display with mouse as the outgroup.
    child_x, child_y = 146, y[0]
    for i, x in enumerate([116, 87, 58, 29], start=1):
        add(f'<path d="M{child_x} {child_y}H{x}V{y[i]}H146" stroke="{INK}" stroke-width="2.7" stroke-linejoin="round" fill="none"/>')
        child_x, child_y = x, (child_y + y[i]) / 2
        add(f'<circle cx="{x}" cy="{child_y}" r="3.5" fill="{INK}"/>')
    for i, sp in enumerate(SPECIES):
        cy = y[i]
        label(158, cy-1, NAMES[i], 18, INK, 600)
        label(158, cy+17, sp, 15, DIM)
        end = pos(lengths[sp])
        add(f'<rect x="382" y="{cy-4}" width="{end-382:.2f}" height="8" rx="4" fill="#cedde5"/>')
        markers = []
        for row in sorted((r for r in spans if r["assembly"] == sp), key=lambda r: r["strand"]):
            a, b = int(row["start"]), int(row["end"])
            assert 1 <= a <= b <= lengths[sp] and b - a + 1 == int(row["length"])
            x = pos((a+b)/2)
            reverse = row["strand"] == "-"
            color = ORANGE if reverse else BLUE
            yy = cy+1 if reverse else cy-15
            tip = f'{row["locus"]} · {sp} chrX {a:,}–{b:,} ({row["strand"]})'
            add(f'<rect x="{x-1.25:.2f}" y="{yy}" width="2.5" height="14" fill="{color}"><title>{escape(tip)}</title></rect>')
            if row["locus"] in flagged:
                # Mark the sampled X interval, not the location of the secondary hit.
                dy = cy + 9 if reverse else cy - 9
                markers.append(f'<path d="M{x:.2f} {dy-7}l6 7-6 7-6-7Z" fill="{highlight}" stroke="white" '
                               f'stroke-width="1"><title>{escape(tip)}</title></path>')
                if sp == "hg38":
                    label(round(x, 2), cy-19, row["locus"][-2:], 14, highlight, 700, "middle")
        svg.extend(markers)
    label(24, 401, "IQ-TREE and BPP agree on all unrooted splits (RF = 0)", 16, INK, 600)
    for x, color, text in [(692, BLUE, "Forward (+)"), (887, ORANGE, "Reverse (−)")]:
        add(f'<rect x="{x}" y="387" width="5" height="14" fill="{color}"/>')
        label(x+13, 400, text, 16, DIM)
    add("</g></svg>")
    return "\n".join(svg) + "\n"


if __name__ == "__main__":
    (HERE / "chrX.svg").write_bytes(figure().encode("utf-8"))

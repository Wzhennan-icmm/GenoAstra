#!/usr/bin/env python3
"""Screen the five-mammal example for long disjoint hits. No sequence editing."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path
import re

SPECIES = ("hg38", "panTro6", "gorGor6", "rheMac10", "mm39")
PRIMARY = re.compile(r"chr(?:[0-9]+|2A|2B|X|Y)")
CUTS = [(80, 70), (80, 75), (80, 80), (90, 80), (90, 95)]


def audit(intervals, indir, outdir):
    with intervals.open() as fh:
        positions = {(r["locus"], r.get("assembly") or r["species"]):
                     (int(r["start"]), int(r["end"]), r["strand"]) for r in csv.DictReader(fh, delimiter="\t")}
    loci = sorted({k[0] for k in positions})
    if len(loci) != 50 or len(positions) != 250:
        raise ValueError("Expected the strictly sampled 50-locus data set")
    cases = defaultdict(list)
    for target in SPECIES:
        with (indir / (target + ".tsv")).open() as fh:
            for line in fh:
                query, chrom, qlen, qa, qb, sa, sb, ident, score, _ = line.split()
                locus, source = query.split("-")
                if locus == "control":
                    continue
                a, b, strand = positions[locus, target]
                length = int(qlen)
                left, right, _ = positions[locus, source]
                if length != right - left + 1:
                    raise ValueError("Unexpected query length for " + query)
                coverage = 100 * (abs(int(qb) - int(qa)) + 1) / length
                if coverage < 80 or float(ident) < 70:
                    continue
                s1, s2 = int(sa), int(sb)
                x, y = sorted((s1, s2))
                overlap = max(0, min(b, y) - max(a, x) + 1) if chrom == "chrX" else 0
                # All queries were oriented to the human reference before MAFFT.
                if overlap * 5 >= 4 * (b - a + 1) and (s1 > s2) == (strand == "-"):
                    kind = "expected"
                elif overlap:
                    kind = "overlap"
                elif PRIMARY.fullmatch(chrom):
                    kind = "elsewhere"
                else:
                    kind = "other_record"
                cases[locus, source, target].append(
                    (float(score), float(ident), f"{chrom}:{x}-{y}", coverage, kind))
    outdir.mkdir(parents=True, exist_ok=True)
    with (outdir / "searches.tsv").open("w", newline="") as detail, (outdir / "screen.tsv").open("w", newline="") as summary:
        rows = csv.writer(detail, delimiter="\t", lineterminator="\n")
        table = csv.writer(summary, delimiter="\t", lineterminator="\n")
        rows.writerow(["locus", "query", "target", "expected_bits", "best_other_bits", "other_identity",
                       "other_location", "overlapping_hsps", "nonprimary_hsps"] +
                      ["other_hsps_%d_%d" % pair for pair in CUTS])
        table.writerow(["locus", "self_found_of_5", "forward_found_of_4", "return_found_of_4",
                        "searches_with_nonprimary_hit"] + ["searches_with_other_%d_%d" % pair for pair in CUTS])
        for locus in loci:
            found = [0, 0, 0]
            alt = 0
            flagged = [0] * len(CUTS)
            for target in SPECIES:
                for source in SPECIES:
                    if source != target and "hg38" not in (source, target):
                        continue
                    hits = cases[locus, source, target]
                    expected = max((h[0] for h in hits if h[4] == "expected"), default=None)
                    found[0 if source == target else 1 if source == "hg38" else 2] += expected is not None
                    other = [h for h in hits if h[4] == "elsewhere"]
                    best = max(other)[:3] if other else (".", ".", ".")
                    partial = sum(h[4] == "overlap" for h in hits)
                    aux = sum(h[4] == "other_record" for h in hits)
                    alt += bool(aux)
                    counts = [sum(h[1] >= ident and h[3] >= cov for h in other) for cov, ident in CUTS]
                    for j, count in enumerate(counts):
                        flagged[j] += bool(count)
                    rows.writerow([locus, source, target, expected or ".", *best, partial, aux, *counts])
            table.writerow([locus, *found, alt, *flagged])
            if found[0] != 5:
                raise ValueError("Missing self alignment in " + locus)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("intervals", type=Path)
    p.add_argument("hits", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    audit(args.intervals, args.hits, args.out)

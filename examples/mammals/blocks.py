#!/usr/bin/env python3
"""Chain coordinate PAFs using GenoAstra and retain the blocks used in the figures."""
import argparse
import csv
import gzip
import hashlib
import shlex
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import mumsyn as ga
from align import MD5, PAIRS, names, TILE, MOUSE_TILE

# Minimum alignment span, maximum chaining gap, minimum block span,
# minimum supporting alignments, minimum summed target span.
PRIMATES = (20_000, 1_000_000, 1_000_000, 3, 500_000)
MOUSE = (250, 1_000_000, 1_000_000, 10, 10_000)
MAPQ = 20
FIELDS = ["r", "rs", "re", "q", "qs", "qe", "strand", "n", "aligned", "idy"]


def mouse_blocks(alns, gap, span):
    """Chain short, sparse conserved segments twice at increasing scales.

    The second pass scores local spans, but endpoints, counts, summed target
    bases and identity in the returned blocks refer to the original hits.
    """
    local = ga.build_blocks(alns, max_gap=100_000, min_block=1_000, min_alns=2)
    support = {}
    for block in local:
        anchor = ga.Aln(block["r"], block["q"], block["rs"], block["re"],
                        block["qs"], block["qe"], block["strand"], block["idy"])
        support[anchor] = block["_alns"]
    chains = ga.build_blocks(list(support), max_gap=gap, min_block=span, min_alns=3)
    for block in chains:
        hits = [hit for anchor in block["_alns"] for hit in support[anchor]]
        block["_alns"] = hits
        block["n"] = len(hits)
        block["aligned"] = sum(hit.rlen for hit in hits)
        block["idy"] = round(sum(hit.idy * hit.rlen for hit in hits) / block["aligned"], 2)
    return chains


def summarize(folder, pair, output):
    a, b = pair.split("-")
    data = json.loads((folder / (pair + ".json")).read_text())
    assert (a, b) == (data["target"], data["query"])
    assert data["md5"] == {a: MD5[a], b: MD5[b]}
    assert data["tile"] == (MOUSE_TILE if b == "mm39" else TILE)
    assert data.get("hardmask", False) == (b == "mm39")
    minimum, gap, span, support, aligned = MOUSE if b == "mm39" else PRIMATES
    total = 0
    paf_hash = hashlib.sha256()
    with TemporaryDirectory() as td:
        small = Path(td) / "filtered.paf"
        with gzip.open(folder / (pair + ".paf.gz"), "rt") as src, small.open("w") as out:
            for line in src:
                total += 1
                paf_hash.update(line.encode("ascii"))
                t = line.split()
                if not MAPQ <= int(t[11]) < 255:
                    continue
                if min(int(t[3]) - int(t[2]), int(t[8]) - int(t[7])) >= minimum:
                    out.write(line)
        alns, rl, ql = ga.read_paf(str(small))
    assert total == data["records"]
    for db, lengths in [(a, rl), (b, ql)]:
        assert set(data["sizes"][db]) == set(names(db))
        assert all(data["sizes"][db][k] == v for k, v in lengths.items())
    chains = (mouse_blocks(alns, gap, span) if b == "mm39" else
              ga.build_blocks(alns, gap, span, support))
    blocks = [x for x in chains if x["n"] >= support and x["aligned"] >= aligned]
    if not blocks:
        raise ValueError("No retained blocks for " + pair)
    for block in blocks:
        output.writerow([a, b] + [block[k] for k in FIELDS])
    info = [a, b, total, len(alns), len(blocks),
            sum(x["strand"] == "+" for x in blocks), sum(x["strand"] == "-" for x in blocks)]
    print(*info)
    audit = [a, b, MD5[a], MD5[b], data["tile"], paf_hash.hexdigest(), shlex.join(data["command"])]
    return data["sizes"], info, audit


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pairs", type=Path, help="Folder containing the four PAF.gz / JSON pairs")
    p.add_argument("--out", type=Path, default=Path("tables"))
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    sizes = {}
    audits = []
    with (args.out / "blocks.tsv").open("w", newline="") as fb, \
            (args.out / "summary.tsv").open("w", newline="") as fs:
        output = csv.writer(fb, delimiter="\t", lineterminator="\n")
        stats = csv.writer(fs, delimiter="\t", lineterminator="\n")
        output.writerow(["target", "query"] + FIELDS)
        stats.writerow(["target", "query", "primary", "retained", "blocks", "forward", "reverse"])
        for pair in PAIRS:
            lengths, info, audit = summarize(args.pairs, pair, output)
            audits.append(audit)
            stats.writerow(info)
            for db, chroms in lengths.items():
                if db in sizes and sizes[db] != chroms:
                    raise ValueError("Inconsistent assembly sizes for " + db)
                sizes[db] = chroms
    with (args.out / "provenance.tsv").open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["target", "query", "target_fa_gz_md5", "query_fa_gz_md5",
                         "query_tile_bp", "uncompressed_12col_paf_sha256", "command"])
        writer.writerows(audits)
    with (args.out / "chromosomes.tsv").open("w", newline="") as f:
        f.write("assembly\tchromosome\tbp\n")
        for db in MD5:
            for chrom in names(db):
                f.write(f"{db}\t{chrom}\t{sizes[db][chrom]}\n")


if __name__ == "__main__":
    main()

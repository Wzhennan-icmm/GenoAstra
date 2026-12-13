#!/usr/bin/env python3
"""Run the independent five-assembly BLASTN screen from the published intervals.
Requires the five UCSC *.fa.gz archives and makeblastdb, blastn and gzip on PATH.
Each genome database is built separately and removed with its private temp directory.
"""
import argparse
import gzip
import hashlib
from pathlib import Path
import subprocess
import tempfile

from audit import SPECIES
from plot import read

RC = str.maketrans("ACGT", "TGCA")


def chromosome(archive, meta):
    with archive.open("rb") as fh:
        if hashlib.file_digest(fh, "md5").hexdigest() != meta["archive_md5"]:
            raise ValueError("Wrong assembly archive: " + str(archive))
    data = bytearray()
    keep = False
    with gzip.open(archive, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if keep:
                    break
                keep = line.split()[0] == b">chrX"
            elif keep:
                data.extend(line.strip().upper())
    if hashlib.sha256(data).hexdigest() != meta["chrX_uppercase_sha256"]:
        raise ValueError("Chromosome X differs from the published input")
    return data


def main(root, dest, threads):
    dest.mkdir(parents=True, exist_ok=False)
    rows = read("strict-intervals.tsv")
    queries = {}
    controls = {}
    for meta in read("assemblies.tsv"):
        src = meta["assembly"]
        dna = chromosome(root / (src + ".fa.gz"), meta)
        for row in rows:
            if row["assembly"] != src:
                continue
            seq = dna[int(row["start"])-1:int(row["end"])].decode("ascii")
            if row["strand"] == "-":
                seq = seq.translate(RC)[::-1]
            assert len(seq) == int(row["length"]) and not set(seq) - set("ACGT")
            queries[row["locus"], src] = seq
        if src == "hg38":
            controls[src] = dna[108479738:108480738].decode("ascii")
        del dna
    assert len(queries) == 250
    for target in SPECIES:
        with tempfile.TemporaryDirectory(dir=dest) as scratch:
            db = Path(scratch) / "genome"
            fa = Path(scratch) / "queries.fa"
            with fa.open("w") as out:
                for locus, src in sorted(queries, key=lambda p: (p[0], SPECIES.index(p[1]))):
                    if target in ("hg38", src) or src == "hg38":
                        print(">" + locus + "-" + src, queries[locus, src], sep="\n", file=out)
                if target == "mm39":
                    print(">control-hg38", controls["hg38"], sep="\n", file=out)
            with subprocess.Popen(["gzip", "-dc", str(root / (target + ".fa.gz"))], stdout=subprocess.PIPE) as stream:
                subprocess.run(["makeblastdb", "-dbtype", "nucl", "-parse_seqids", "-title", target,
                                "-out", str(db), "-in", "-"], stdin=stream.stdout, check=True)
                if stream.wait():
                    raise RuntimeError("gzip failed on " + target)
            subprocess.run(["blastn", "-db", str(db), "-query", str(fa), "-task", "blastn",
                            "-word_size", "11", "-dust", "yes", "-soft_masking", "true", "-evalue", "1e-10",
                            "-perc_identity", "70", "-qcov_hsp_perc", "50", "-max_target_seqs", "100000",
                            "-num_threads", str(threads), "-outfmt",
                            "6 qseqid sseqid qlen qstart qend sstart send pident bitscore evalue",
                            "-out", str(dest / (target + ".tsv"))], check=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archives", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--threads", type=int, default=4)
    args = p.parse_args()
    main(args.archives.resolve(), args.out.resolve(), args.threads)

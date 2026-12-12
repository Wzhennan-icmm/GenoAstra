#!/usr/bin/env python3
"""Optional LASTZ smoke test on two homologous intervals. Downloads ~2 GB.

From a GenoAstra checkout after building nucmer and mummer-lastz:
    python3 gpu_tests/lastz_repeat_mammals.py [BUILD_DIR]
Only temporary FASTA, PAF and delta files are created.
"""
import concurrent.futures
import gzip
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "examples/mammals"))
from align import MD5, valid


def interval(work, db, chrom, start, end):
    archive = work / (db + ".fa.gz")
    url = f"https://hgdownload.soe.ucsc.edu/goldenPath/{db}/bigZips/{archive.name}"
    subprocess.run(["curl", "-fsSL", "--retry", "2", "--max-time", "480",
                    "-o", str(archive), url], check=True)
    if not valid(archive, db):
        raise ValueError(f"{db} FASTA checksum mismatch, expected {MD5[db]}")
    take = False
    pos = 0
    data = bytearray()
    with gzip.open(archive, "rb") as fa:
        for line in fa:
            if line.startswith(b">"):
                if take:
                    break
                take = line[1:].split()[0].decode() == chrom
            elif take:
                bases = line.strip()
                if pos + len(bases) > start:
                    data.extend(bases[max(0, start - pos):end - pos])
                pos += len(bases)
                if pos >= end:
                    break
    assert len(data) == end - start
    key = f"{db}_{chrom}_{start}_{end}"
    print(key, "0-based, half-open", "sequence SHA-256", hashlib.sha256(data).hexdigest(), flush=True)
    out = work / (db + ".fa")
    out.write_bytes(f">{key}\n".encode() + data + b"\n")
    return out


def union_size(intervals):
    total = end = 0
    for a, b in sorted(intervals):
        total += max(0, b - max(a, end))
        end = max(b, end)
    return total


def example(work, build):
    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        ref = pool.submit(interval, work, "hg38", "chr2", 10_000_000, 10_200_000)
        qry = pool.submit(interval, work, "panTro6", "chr2A", 9_600_000, 10_800_000)
        inputs = [ref.result().name, qry.result().name]
    env = dict(os.environ, MUMMER_LASTZ=str(build / "mummer-lastz"))
    print("mode\trecords\ttarget_union_bp\tquery_union_bp\tmax_target_span_bp", flush=True)
    # Limit this comparison to seeding and HSP extension. Avoid conflating
    # the gapped aligner's treatment of overlapping HSPs with seed filtering.
    for mode in ("off", "auto", "0.99"):
        paf = work / (mode + ".paf")
        cmd = [str(build / "nucmer"), "--aligner", "lastz", "--lastz-repeat", mode,
               "--engine-opts", "--unmask --notransition --step=5 --nogapped", "-t", "1",
               "-p", mode, "--paf", paf.name] + inputs
        p = subprocess.run(cmd, cwd=work, env=env, text=True, stderr=subprocess.PIPE, timeout=180)
        if p.returncode:
            raise RuntimeError(p.stderr[-1500:])
        if mode != "off":
            diag = [s for s in p.stderr.splitlines() if "removed_positions=" in s]
            if not diag or not re.search(r"removed_positions=[0-9]+", diag[0]):
                raise RuntimeError(p.stderr[-1500:])
            print(diag[0], flush=True)
        rows = [line.split("\t", 12) for line in paf.read_text().splitlines()]
        if not rows:
            raise ValueError("No alignments in mode " + mode)
        target = [(int(t[7]), int(t[8])) for t in rows]
        query = [(int(t[2]), int(t[3])) for t in rows]
        print(mode, len(rows), union_size(target), union_size(query),
              max(b - a for a, b in target), sep="\t", flush=True)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        example(Path(tmp), Path(sys.argv[1] if len(sys.argv) > 1 else ".").resolve())

#!/usr/bin/env python3
"""Align all autosomes and X for one adjacent pair in the mammal example.

Run in a scratch directory with ~12 GB of free disk space per simultaneous pair.
The UCSC MD5 values refer to the compressed files in each bigZips/md5sum.txt.
"""
import argparse
import concurrent.futures
import gzip
import hashlib
import json
from pathlib import Path
import shlex
import subprocess

MD5 = {
    "hg38": "1c9dcaddfa41027f17cd8f7a82c7293b",
    "mm39": "41ace1b7157b98b393746aef5d1287a8",
    "panTro6": "e8c43676e041465ca687400c8e52ba9b",
    "gorGor6": "bae4990b5617ec61a488389e1c2c9da6",
    "rheMac10": "704053b75131c042f09ef4bae0b1a5ab",
}
PAIRS = ["hg38-mm39", "hg38-panTro6", "panTro6-gorGor6", "gorGor6-rheMac10"]
TILE = 1_000_000
MOUSE_TILE = 2_000
MASK = bytes.maketrans(b"acgt", b"NNNN")


def names(db):
    last = {"mm39": 19, "rheMac10": 20}.get(db, 22)
    ids = [str(i) for i in range(1, last + 1)] + ["X"]
    if db in ("panTro6", "gorGor6"):
        ids[1:2] = ["2A", "2B"]
    return ["chr" + x for x in ids]


def valid(path, db):
    if not path.exists():
        return False
    with path.open("rb") as fd:
        return hashlib.file_digest(fd, "md5").hexdigest() == MD5[db]


def prepare(db, query, mouse, tile):
    src = Path(db + ".fa.gz")
    for server in ("hgdownload.soe.ucsc.edu", "hgdownload-euro.soe.ucsc.edu"):
        if valid(src, db):
            break
        url = f"https://{server}/goldenPath/{db}/bigZips/{src}"
        print("Downloading", url)
        part = src.with_suffix(".part")
        result = subprocess.run(["curl", "-fsSL", "--retry", "2", "--max-time", "600",
                                 "--connect-timeout", "20", "-o", str(part), url])
        if not result.returncode and valid(part, db):
            part.replace(src)
            break
    else:
        raise RuntimeError(f"Download or MD5 verification failed for {src}")
    print("Verified", src, MD5[db])
    suffix = ".masked" if mouse else ""
    target = Path(db + suffix + (".tiles.fa" if query else ".chrom.fa"))
    sizes = {}
    with target.open("wb") as out, gzip.open(src, "rb") as fa:
        def emit(key, buf):
            if key not in names(db):
                return
            if key in sizes or not buf:
                raise ValueError(key)
            sizes[key] = len(buf)
            if mouse:
                buf = buf.translate(MASK)
            if query:
                for pos in range(0, len(buf), tile):
                    out.write(f">{key}:{pos}\n".encode())
                    out.write(buf[pos:pos + tile])
                    out.write(b"\n")
            else:
                out.write(f">{key}\n".encode())
                out.write(buf)
                out.write(b"\n")
        key, buf = None, bytearray()
        keep = False
        for line in fa:
            if line.startswith(b">"):
                emit(key, buf)
                key, buf = line[1:].split()[0].decode(), bytearray()
                keep = key in names(db)
            elif keep:
                buf.extend(line.rstrip())
        emit(key, buf)
    if set(sizes) != set(names(db)):
        raise ValueError((db, sizes))
    print(db, len(sizes), "chromosomes,", sum(sizes.values()), "bp")
    return target, {key: sizes[key] for key in names(db)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pair", choices=PAIRS)
    parser.add_argument("--nucmer", default="nucmer")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    a, b = args.pair.split("-")
    mouse = b == "mm39"
    tile = MOUSE_TILE if mouse else TILE
    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        ref = pool.submit(prepare, a, False, mouse, tile)
        qry = pool.submit(prepare, b, True, mouse, tile)
        fa, left = ref.result()
        fb, right = qry.result()
    # One genome-wide index. Wider windows reduce memory on a 16 GiB CPU runner.
    # Tiling the query bounds single-thread working sets and leaves no gaps.
    preset = "asm20" if mouse or b == "rheMac10" else "asm10"
    opts = ("-k 14 -w 15 -f 75 -g 1000 -r 200,1000 -m 35 -s 120 -A 2 -B 4 -O 8,24 -E 2,1" if mouse else
            "-k 19 -w 75 -f 12 -g 5000 -r 500,10000")
    raw = Path(args.pair + ".tiles.paf")
    cmd = [args.nucmer, "--aligner", "minimap2", "--preset", preset,
           "--engine-opts", opts, "--primary-only", "-t", str(args.threads),
           "--delta", "/dev/null", "--paf", str(raw), str(fa), str(fb)]
    print(shlex.join(cmd))
    subprocess.run(cmd, check=True)
    out = Path("results")
    out.mkdir(exist_ok=True)
    count = 0
    # Restore chromosome-level PAF coordinates (0-based, end-exclusive).
    # Retain the 12 required columns for plotting, not per-base extraction.
    with raw.open() as src, gzip.open(out / (args.pair + ".paf.gz"), "wt") as dest:
        for row in src:
            fields = row.rstrip().split("\t", 12)[:12]
            name, start = fields[0].split(":")
            start = int(start)
            q0, q1 = start + int(fields[2]), start + int(fields[3])
            assert 0 <= q0 < q1 <= right[name]
            assert 0 <= int(fields[7]) < int(fields[8]) <= left[fields[5]] == int(fields[6])
            fields[:4] = [name, str(right[name]), str(q0), str(q1)]
            dest.write("\t".join(fields) + "\n")
            count += 1
    if not count:
        raise RuntimeError("No alignments")
    meta = dict(target=a, query=b, command=cmd, tile=tile, hardmask=mouse, records=count,
                md5={a: MD5[a], b: MD5[b]}, sizes={a: left, b: right})
    (out / (args.pair + ".json")).write_text(json.dumps(meta, indent=2) + "\n")
    print(args.pair, count, "primary alignment records")


if __name__ == "__main__":
    main()

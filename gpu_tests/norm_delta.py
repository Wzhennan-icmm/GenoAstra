#!/usr/bin/env python3
"""Print a canonical form of a nucmer .delta (or .sam) file, independent of
the order in which the nucmer threads wrote the alignments.

Usage: norm_delta.py FILE > FILE.norm
Two runs of nucmer produced the same alignments iff the canonical forms are
identical (e.g. cmp a.norm b.norm).
"""
import sys


def norm_delta(path):
    with open(path) as f:
        lines = f.read().split("\n")[2:]  # skip the file paths and NUCMER lines
    recs, hdr, cur = [], None, None
    for line in lines:
        if not line:
            continue
        if line.startswith(">"):
            hdr = line
            continue
        cur = [hdr, line] if cur is None else cur + [line]
        if line.strip() == "0":  # end of an alignment record
            recs.append("\n".join(cur))
            cur = None
    return sorted(recs)


def norm_sam(path):
    with open(path) as f:
        return sorted(l for l in f.read().split("\n") if l and not l.startswith("@"))


def main():
    path = sys.argv[1]
    recs = norm_sam(path) if path.endswith(".sam") else norm_delta(path)
    sys.stdout.write("\n".join(recs) + "\n")


if __name__ == "__main__":
    main()

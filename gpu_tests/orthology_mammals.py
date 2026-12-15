#!/usr/bin/env python3
"""Recheck one complete UCSC assembly against the five-mammal strict X sample.

python3 gpu_tests/orthology_mammals.py mm39 run/phylo out-mm39 --threads 4

Use the strict run from examples/phylogeny/reproduce.sh or supply the extracted
mammal-locus-checks artifact directory. A local --archive mm39.fa.gz avoids
downloading the target. The prior single-HSP, primary-chromosome screen is a
regression reference, not a truth set for orthology.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import mumsyn
import genoastra_orthology as orthology

TABLES = ROOT / "examples" / "phylogeny" / "tables"
REF = "hg38"
SPECIES = (REF, "panTro6", "gorGor6", "rheMac10", "mm39")
LOCI = ["locus_%04d" % i for i in range(1, 51)]


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sample(root):
    folder = root / "run" / "phylo" if (root / "run" / "phylo").is_dir() else root
    strict = {(r["locus"], r["assembly"]): r for r in rows(TABLES / "strict-intervals.tsv")}
    intervals = rows(folder / "loci.tsv")
    local = {(r["locus"], r["species"]): r for r in intervals}
    if local.keys() != strict.keys() or len(local) != len(intervals) or len(local) != 250:
        raise ValueError("Incomplete five-mammal sample")
    candidates = []
    for locus in LOCI:
        seqs = mumsyn.read_fasta_str(folder / "loci" / (locus + ".fa"))
        dna = {sp: seq.upper() for sp, seq in seqs}
        if len(seqs) != len(SPECIES) or set(dna) != set(SPECIES):
            raise ValueError("Unexpected FASTA names at " + locus)
        regions = {}
        for sp in SPECIES:
            row, expected = local[locus, sp], strict[locus, sp]
            # The original run tiled the non-human X chromosomes. The whole
            # assembly and the published check use the untiled coordinate system.
            chrom, _, off = row["sequence"].partition("_")
            start, end = (int(row[k]) + int(off or 0) for k in ("start", "end"))
            key = (chrom, start, end, row["strand"])
            if key != (expected["chromosome"], int(expected["start"]),
                       int(expected["end"]), expected["strand"]):
                raise ValueError("Different sample at " + locus + " " + sp)
            if len(dna[sp]) != end - start + 1 or set(dna[sp]) - set("ACGT"):
                raise ValueError("Wrong length or ambiguous bases at " + locus + " " + sp)
            regions[sp] = (*key, float(row["alignment_identity"]))
        candidates.append((regions, [(sp, dna[sp]) for sp in SPECIES]))
    return candidates


def archive(target, supplied, scratch):
    meta = next(r for r in rows(TABLES / "assemblies.tsv") if r["assembly"] == target)
    url = meta["url"]
    path = supplied or (Path(scratch) / (target + ".fa.gz"))
    for src in [url, url.replace("hgdownload.", "hgdownload-euro.")]:
        if not supplied:
            proc = subprocess.run(["curl", "-fsSL", "--retry", "2", "--connect-timeout",
                                   "20", "--max-time", "600", "-o", str(path), src])
            if proc.returncode:
                continue
        with path.open("rb") as f:
            if hashlib.file_digest(f, "md5").hexdigest() == meta["archive_md5"]:
                return path
        if supplied:
            break
    raise ValueError("Cannot obtain the MD5-verified UCSC archive for " + target)


def compare(target, dest, status):
    baseline = {(r["locus"], r["query"]): r for r in rows(TABLES / "searches.tsv")
                if r["target"] == target}
    observed = rows(dest / "searches.tsv")
    current = {(r["locus"], r["source"]): r for r in observed}
    if (len(current) != len(observed) or current.keys() != baseline.keys()
            or any(r["target"] != target for r in observed)):
        raise ValueError("Missing, extra or duplicate searches for " + target)
    old, new, old_missing, new_missing = set(), set(), set(), set()
    with (dest / "comparison.tsv").open("w", newline="") as f:
        table = csv.writer(f, delimiter="\t", lineterminator="\n")
        table.writerow(["locus", "source", "target", "old_competing", "new_competing",
                        "old_expected", "new_expected", "new_witness"])
        for key, r in current.items():
            prev = baseline[key]
            if int(prev["other_hsps_80_80"]):
                old.add(key)
            if int(r["other_qbp"]):
                new.add(key)
            if prev["expected_bits"] == ".":
                old_missing.add(key)
            if not int(r["expected"]):
                new_missing.add(key)
            table.writerow([*key, target, int(key in old), int(key in new),
                            int(key not in old_missing), int(key not in new_missing),
                            r["other_location"]])

    def indices(keys):
        return sorted({LOCI.index(locus) + 1 for locus, _ in keys})

    flags, missing = indices(new), indices(new_missing)
    if status != ["competing" if i in flags else "unsupported" if i in missing
                  else "supported" for i in range(1, 51)]:
        raise AssertionError("Locus states disagree with searches.tsv")
    result = dict(target=target, queries=len(current), status=status,
                  old_competing=indices(old), new_competing=flags,
                  old_missing=indices(old_missing), new_missing=missing,
                  expected=len(current) - len(new_missing),
                  self_found=50 - sum(src == target for _, src in new_missing),
                  competing_searches=len(new), old_competing_searches=len(old),
                  added_searches=len(new - old), lost_searches=len(old - new))
    (dest / "comparison.json").write_text(json.dumps(result, indent=2) + "\n")
    print("MAMMAL", json.dumps(result), flush=True)
    if old - new or result["self_found"] != 50:
        raise AssertionError("A known competing hit or self-match was lost on " + target)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", choices=SPECIES)
    parser.add_argument("sample", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--auto", action="store_true", help="use the adaptive competing identity threshold")
    args = parser.parse_args()
    candidates = sample(args.sample)
    args.out.mkdir(parents=True, exist_ok=False)
    with tempfile.TemporaryDirectory() as scratch:
        path = archive(args.target, args.archive, scratch)
        states = orthology.screen(candidates, {args.target: path}, REF, args.out,
                                  threads=args.threads, targets=[args.target], auto=args.auto)
    compare(args.target, args.out, states)
    if args.target == "mm39":
        check = next(r for r in rows(args.out / "searches.tsv")
                     if r["locus"] == "locus_0007" and r["source"] == "hg38")
        print("MOUSE_WITNESS", json.dumps(check))
        assert check["expected"] == "1" and check["other_location"].startswith("chr15:")
        assert int(check["other_qbp"]) == int(check["qlen"])

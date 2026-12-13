#!/usr/bin/env python3
"""Exercise real, unlabelled A00 traces. Usage: bpp_many_species.py BPP488 BPP470"""
import argparse
import csv
import math
from pathlib import Path
import random
import re
import statistics
import sys
import tempfile

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import mumsyn as m


# Neither the input order nor alphabetical order follows the tree.
NAMES = list("GACHFBDJKIE")
TREE = "(((H,B),(K,(D,A))),(((F,J),C),(E,(I,G))));"
CLADES = {",".join(sorted(s)) for s in
          ("HB", "DA", "KDA", "HBKDA", "FJ", "FJC", "IG", "EIG", "FJCEIG", "ABCDEFGHIJK")}
EXPECTED = {(kind, c) for kind in ("theta", "tau") for c in CLADES}
MAP = "Map of populations and ancestors"


def verify_trace(directory, sep, nsample):
    # With single-letter species, native BPP labels provide an independent
    # oracle for node numbers in both the ABC and A,B,C dialects.
    log = (directory / "bpp.log").read_text(errors="replace")
    lines = log.rsplit(MAP, 1)[1].splitlines()
    labels = {}
    for line in lines[2:23]:  # skip the title suffix and the Species header
        index, label, *_ = line.split()
        labels[int(index)] = ",".join(sorted(label.replace(",", "")))
    assert set(labels.values()) == set(NAMES) | CLADES, labels
    with (directory / "out.mcmc.txt").open() as f:
        header = f.readline().split()
        rows = [line.split() for line in f if line.strip()]
    assert len(rows) == nsample and all(len(row) == len(header) for row in rows)
    means = {}
    for i, column in enumerate(header):
        if not column.startswith(("theta", "tau")):
            continue
        match = re.fullmatch(r"(theta|tau)" + sep + r"(\d+)", column)
        assert match, column
        key = match[1], labels[int(match[2])]
        assert key not in means, key
        means[key] = statistics.mean(float(row[i]) for row in rows)
    assert set(means) == EXPECTED, set(means) ^ EXPECTED
    return means


def check(exe, sep, root):
    parser = argparse.ArgumentParser()
    m.add_tree_args(parser)
    args = parser.parse_args(["--bpp-mode", "A00", "--bpp-tree", TREE, "--seed", "79",
                              "--bpp-runs", "2", "--bpp-burnin", "250",
                              "--bpp-nsample", "500", "--bpp-sampfreq", "1"])
    args.out = str(root)
    rng = random.Random(716)
    loci = ["locus_%d" % i for i in range(5)]
    for locus in loci:
        base = rng.choices("ACGT", k=192)
        records = [(name, "".join(rng.choice("ACGT".replace(x, "")) if rng.random() < 0.02 else x
                                  for x in base)) for name in NAMES]
        m.write_fasta(root / (locus + ".aln.fa"), records)
    info = m.run_bpp(args, exe, loci, str(root), NAMES, str(root), 1, None)
    bdir = root / "bpp"
    chains = [verify_trace(bdir / ("A00_run%d" % i), sep, args.bpp_nsample) for i in (1, 2)]
    params = info["A00"]["params"]
    assert len(params) == len(EXPECTED)
    assert {(p["param"], p["clade"]) for p in params} == EXPECTED
    for p in params:
        key = p["param"], p["clade"]
        expected = [chain[key] for chain in chains]
        assert len(p["run_means"]) == 2 and p["n"] == len(key[1].split(","))
        assert all(math.isclose(a, b) for a, b in zip(p["run_means"], expected)), key
        assert math.isclose(p["mean"], statistics.mean(expected)), key
    with (bdir / "A00_parameters.tsv").open() as f:
        table = list(csv.DictReader(f, delimiter="\t"))
    assert len(table) == len(EXPECTED)
    assert {(r["parameter"], r["clade"]) for r in table} == EXPECTED
    for row in table:
        key = row["parameter"], row["clade"]
        # The exported table uses six significant digits.
        assert math.isclose(float(row["mean"]), statistics.mean(c[key] for c in chains), rel_tol=5e-6), key
    print(info["version"], "11 species, 2 chains: 10 tau and 10 theta clades and means verified")


def diagnostics(root):
    for directory in sorted((root / "bpp").glob("A00_run*")):
        print(directory.name, file=sys.stderr)
        log = directory / "bpp.log"
        trace = directory / "out.mcmc.txt"
        if log.exists():
            lines = log.read_text(errors="replace").splitlines()
            index = next((i for i, line in enumerate(lines) if MAP in line), len(lines))
            print("\n".join(lines[max(0, index-4):index+26]), file=sys.stderr)
        if trace.exists():
            with trace.open(errors="replace") as f:
                print("out.mcmc.txt:", f.readline().strip(), file=sys.stderr)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("bpp488", type=Path)
    cli.add_argument("bpp470", type=Path)
    opts = cli.parse_args()
    for binary, sep in ((opts.bpp488, ":"), (opts.bpp470, "_")):
        with tempfile.TemporaryDirectory() as d:
            try:
                check(str(binary.resolve(strict=True)), sep, Path(d))
            except (Exception, SystemExit):
                diagnostics(Path(d))
                raise

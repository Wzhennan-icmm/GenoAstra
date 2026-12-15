#!/usr/bin/env python3
"""Controlled BLAST+ regression for the pre-alignment copy screen.

Run python3 -B gpu_tests/orthology_truth.py with makeblastdb and blastn on
PATH. Labels are assigned from the constructed genomes, before searching.
The scored endpoint is a qualifying competing placement, not ancestry.
Reciprocal loss of duplicated ancestors is a separate challenge.
"""
from collections import Counter
import json
from pathlib import Path
from random import Random
import sys
import tempfile


SEED = 375291
REPLICATES = 10
REF, SISTER, OUT = "Ref_1", "Sister", "Out.group"
CHROMS = {SISTER: "chr01.2", REF: "8", OUT: "scaffold:17"}
CASES = {
    "supported": ("single", "reverse_projection", "indel", "short_repeat",
                  "two_contigs", "repeated_half", "cover_799"),
    "competing": ("identical", "tandem", "reverse_copy", "paralog_90pct",
                  "ref_only", "split_copy", "cover_800", "auxiliary",
                  "wrong_projection_with_alternative"),
    "unsupported": ("unrelated_projection", "partial_projection"),
    "challenge": ("reciprocal_loss",),
}


def rc(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def fixtures(root):
    rng = Random(SEED)

    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    def substitute(s, n):
        seq = list(s)
        for i in rng.sample(range(30, len(seq)-30), n):
            seq[i] = rng.choice("ACGT".replace(seq[i], ""))
        return "".join(seq)

    genomes = {sp: {chrom: ""} for sp, chrom in CHROMS.items()}
    candidates, truth = [], []
    for rep in range(REPLICATES):
        for expected, cases in CASES.items():
            for case in cases:
                truth.append((case, rep, expected))
                seq = dna(1000)
                sister, out = substitute(seq, 25), substitute(seq, 85)
                if case.startswith("cover_"):
                    # Blunt, exact fragment ends on a separate contig.
                    sister = out = seq
                elif case == "unrelated_projection" or case == "wrong_projection_with_alternative":
                    sister = dna(1000)
                elif case == "partial_projection":
                    sister = seq[:550] + dna(450)
                elif case == "indel":
                    sister = sister[:410] + dna(15) + sister[410:]
                elif case == "reciprocal_loss":
                    # Before speciation A duplicated to B. Only Sister keeps B.
                    # This history cannot be inferred from local uniqueness.
                    sister = substitute(substitute(seq, 60), 25)
                oriented = {REF: seq, SISTER: sister, OUT: out}
                regions = {}
                for sp, chrom in CHROMS.items():
                    strand = "-" if sp == OUT or (sp == SISTER and case == "reverse_projection") else "+"
                    frag = oriented[sp]
                    record = genomes[sp][chrom] + dna(120)
                    lo = len(record) + 1
                    record += frag if strand == "+" else rc(frag)
                    # An arbitrary parent alignment score should never trump the screen.
                    regions[sp] = (chrom, lo, len(record), strand, 100.0)
                    if case == "tandem" and sp == SISTER:
                        record += sister
                    genomes[sp][chrom] = record
                candidates.append((regions, list(oriented.items())))
                dst = genomes[SISTER]
                key = "extra_%d" % len(truth)
                if case == "identical":
                    dst["chr22"] = dst.get("chr22", "") + dna(120) + sister
                elif case == "reverse_copy":
                    dst[key] = rc(sister)
                elif case == "paralog_90pct":
                    dst[key] = substitute(sister, 100)
                elif case == "ref_only":
                    genomes[REF][key] = seq
                elif case == "split_copy":
                    dst[key] = rc(sister[:430] + "N"*140 + sister[570:])
                elif case.startswith("cover_"):
                    dst[key] = sister[:int(case[-3:])]
                elif case == "auxiliary":
                    genomes[OUT]["unplaced_assembly_fragment_with_long_name_" + key] = out
                elif case == "wrong_projection_with_alternative":
                    dst[key] = seq
                elif case == "short_repeat":
                    dst[key] = sister[:550]
                elif case == "two_contigs":
                    dst[key], dst[key+"_other"] = sister[:500], sister[500:]
                elif case == "repeated_half":
                    dst[key] = sister[:500] + "N"*60 + sister[:500]
    paths = {}
    for sp, records in genomes.items():
        paths[sp] = root / (sp + ".fa")
        with paths[sp].open("w") as f:
            for chrom, s in records.items():
                print(">" + chrom + " synthetic record", file=f)
                for start in range(0, len(s), 71):
                    print(s[start:start+71].lower(), file=f)
    return candidates, paths, truth


def main():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    import genoastra_orthology as o
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        candidates, paths, truth = fixtures(root)
        output = root / "evidence"
        output.mkdir()
        observed = o.screen(candidates, paths, REF, output, threads=2)
    if len(truth) != len(observed):
        raise AssertionError("Unexpected number of classifications")
    by_case = {}
    confusion = Counter()
    failures = []
    for (case, rep, expected), result in zip(truth, observed):
        by_case.setdefault(case, Counter())[result] += 1
        if expected == "challenge":
            continue
        positive = result == "competing"
        confusion[("T" if positive == (expected == "competing") else "F")
                  + ("P" if positive else "N")] += 1
        if result != expected:
            failures.append((case, rep, expected, result))
    print("ORTHOLOGY_CASES", json.dumps(by_case, sort_keys=True))
    print("ORTHOLOGY_TRUTH", json.dumps(dict(
        seed=SEED, replicates=REPLICATES, scored=sum(confusion.values()),
        three_way_errors=len(failures), competition={k: confusion[k] for k in ("TP", "FP", "TN", "FN")},
        reciprocal_loss_unscored=by_case["reciprocal_loss"]), sort_keys=True))
    if failures:
        raise AssertionError("case, replicate, expected, observed: " + str(failures[:20]))


if __name__ == "__main__":
    main()

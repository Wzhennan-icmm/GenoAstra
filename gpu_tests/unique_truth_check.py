#!/usr/bin/env python3
"""Compare the results of mumsyn unique with the truth of gen_unique_genomes.py

Usage: unique_truth_check.py TRUTH.tsv UNIQUE_DIR [--no-protein]

Checks the class of every gene (genes.tsv), the status of the repeat
families (repeat_families.tsv), the de novo repeat family of genome A
(A.denovo_repeats.tsv) and the novel / private sequence of each genome
(composition.tsv). With --no-protein (miniprot not used), the genes with
only a protein homolog elsewhere are expected to be genome-specific.
Prints one line per check; exit status 1 if one fails.
"""
import csv
import sys
from collections import defaultdict

GENE_MAP = {"homolog_of_A": "specific_homolog", "nonsyntenic_copy": "nonsyntenic"}


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main(argv):
    if len(argv) < 2:
        sys.stderr.write(__doc__)
        return 2
    truth, udir = argv[0], argv[1].rstrip("/")
    no_protein = "--no-protein" in argv[2:]
    fails = 0

    def check(ok, what):
        nonlocal fails
        print("%s %s" % ("ok  " if ok else "FAIL", what))
        if not ok:
            fails += 1
    t = rows(truth)
    got = dict(((r["genome"], r["gene"]), r) for r in rows(udir + "/genes.tsv"))
    bad = []
    n = 0
    for r in t:
        if r["kind"] != "gene":
            continue
        n += 1
        want = GENE_MAP.get(r["class"], r["class"])
        if no_protein and want == "specific_homolog":
            want = "specific"
        g = got.get((r["genome"], r["name"]))
        if g is None or g["class"] != want:
            bad.append("%s/%s: expected %s, got %s" % (r["genome"], r["name"], want, g["class"] if g else "nothing"))
    check(not bad and len(got) == n, "gene classes: %d of %d as expected%s"
          % (n - len(bad), n, "" if not bad else " (" + "; ".join(bad[:5]) + ")"))
    fam = dict(((r["genome"], r["family"]), r) for r in rows(udir + "/repeat_families.tsv"))
    for r in t:
        if r["kind"] != "repeat":
            continue
        f = fam.get((r["genome"], r["name"]))
        check(f is not None and f["status"] == r["class"], "repeat family %s in %s: %s (got %s)"
              % (r["name"], r["genome"], r["class"], f["status"] if f else "nothing"))
    others = [(k, f) for k, f in fam.items() if f["status"] and k not in
              set((r["genome"], r["name"]) for r in t if r["kind"] == "repeat")]
    check(not others, "no other repeat family flagged%s" % ("" if not others else ": %s" % others[0][0][1]))
    dn = rows(udir + "/A.denovo_repeats.tsv")
    check(len(dn) == 1 and dn[0]["status"] == "specific" and dn[0]["annotated_as"] == "TEa" and
          int(dn[0]["copies"]) == 8, "de novo repeats of A: one family, 8 copies, specific, annotated TEa (got %s)"
          % ", ".join("%s %s copies %s %s" % (d["family"], d["copies"], d["status"], d["annotated_as"]) for d in dn))
    comp = dict((r["genome"], r) for r in rows(udir + "/composition.tsv"))
    # inserted bases of the simulation (within 5% or 300 bp: alignment ends)
    want = defaultdict(dict)
    for r in t:
        if r["kind"] == "bases":
            want[r["genome"]][r["name"]] = int(r["class"])
    for g in sorted(want):
        c, w = comp[g], want[g]
        okn = abs(int(c["novel_bp"]) - w["novel"]) <= max(300, 0.05 * w["novel"])
        okp = abs(int(c["private_homolog_bp"]) - w["private_homolog"]) <= max(300, 0.05 * w["private_homolog"])
        check(okn and okp and int(c["gaps"]) == w["gaps"],
              "%s: novel %s bp (inserted %d), private with similar sequence %s bp (inserted %d), gaps %s (%d)"
              % (g, c["novel_bp"], w["novel"], c["private_homolog_bp"], w["private_homolog"], c["gaps"], w["gaps"]))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

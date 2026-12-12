#!/usr/bin/env python3
"""Unit test of the BUSCO x synteny classification of mumsyn (no BUSCO run).

Usage: busco_categories_test.py PATH/TO/mumsyn

Two genomes X and Y, two synteny blocks, BUSCO tables in the BUSCO 5 format
(X) and in the BUSCO 4 format without the Strand column (Y); every category
is checked: collinear, other location (same block but displaced, or another
block), one side only, outside synteny, duplicated, partial overlap.
"""
import argparse
import importlib.machinery
import importlib.util
import json
import os
import shutil
import sys
import tempfile


def load(path):
    loader = importlib.machinery.SourceFileLoader("mumsyn_under_test", path)
    spec = importlib.util.spec_from_loader("mumsyn_under_test", loader)
    m = importlib.util.module_from_spec(spec)
    loader.exec_module(m)
    return m


def main():
    m = load(sys.argv[1])
    m.log = lambda msg: None
    d = tempfile.mkdtemp(prefix="busco_cat_")
    try:
        os.makedirs(os.path.join(d, "busco", "tables"))
        with open(os.path.join(d, "busco", "busco.json"), "w") as f:
            json.dump({"lineage": "test_odb10", "dataset": "test_odb10", "version": "test", "genomes": {}}, f)
        x = ["# BUSCO version is: 5.8.2",
             "# The lineage dataset is: test_odb10 (Creation date: 2024-01-08, number of genomes: 1, number of BUSCOs: 10)",
             "# Busco id\tStatus\tSequence\tGene Start\tGene End\tStrand\tScore\tLength\tOrthoDB url\tDescription",
             "b1\tComplete\tchr1\t10000\t11000\t+\t1\t1\tu\tgene one",
             "b2\tComplete\tchr1\t210000\t211000\t+\t1\t1\tu\t",
             "b3\tComplete\tchr1\t20000\t21000\t+\t1\t1\tu\t",
             "b4\tComplete\tchr1\t30000\t31000\t+\t1\t1\tu\t",
             "b5\tComplete\tchr1\t50000\t51000\t+\t1\t1\tu\t",
             "b6\tComplete\tchr1\t150000\t151000\t+\t1\t1\tu\t",
             "b7\tDuplicated\tchr1\t60000\t61000\t+\t1\t1\tu\t",
             "b7\tDuplicated\tchr1\t400000\t401000\t+\t1\t1\tu\t",
             "b8\tFragmented\tchr1\t70000\t70300\t+\t1\t1\tu\t",
             "b9\tMissing",
             "b10\tComplete\tchr1\t99800\t100800\t+\t1\t1\tu\t"]
        y = ["# BUSCO version is: 4.1.4",
             "# The lineage dataset is: test_odb10 (Creation date: 2020-09-10, number of species: 1, number of BUSCOs: 10)",
             "# Busco id\tStatus\tSequence\tGene Start\tGene End\tScore\tLength\tOrthoDB url\tDescription",
             "b1\tComplete\tc1:10000-11000\t1\t1001\t1\t1\tu\t",   # contig:start-end form
             "b2\tComplete\tc2\t140500\t139500\t1\t1\tu\t",         # end before start
             "b3\tComplete\tc1\t80000\t81000\t1\t1\tu\t",
             "b4\tComplete\tc2\t60000\t61000\t1\t1\tu\t",
             "b5\tComplete\tc9\t100\t1100\t1\t1\tu\t",
             "b6\tComplete\tc3\t5000\t6000\t1\t1\tu\t",
             "b7\tComplete\tc1\t60000\t61000\t1\t1\tu\t",
             "b8\tComplete\tc1\t70000\t70300\t1\t1\tu\t",
             "b9\tComplete\tc1\t90000\t91000\t1\t1\tu\t",
             "b10\tComplete\tc1\t99800\t100800\t1\t1\tu\t"]
        for nm, lines in (("X", x), ("Y", y)):
            with open(os.path.join(d, "busco", "tables", nm + ".tsv"), "w") as f:
                f.write("\n".join(lines) + "\n")
        blocks = [{"r": "chr1", "rs": 1, "re": 100000, "q": "c1", "qs": 1, "qe": 100000, "strand": "+"},
                  {"r": "chr1", "rs": 200001, "re": 300000, "q": "c2", "qs": 50001, "qe": 150000, "strand": "-"}]
        results = {"X__Y": {"blocks": blocks, "stats": {"pair": ["X", "Y"]}}}
        state = {"genomes": [{"name": "X", "lens": {"chr1": 500000}},
                             {"name": "Y", "lens": {"c1": 200000, "c2": 200000, "c3": 10000, "c9": 5000}}]}
        args = argparse.Namespace(busco_min_overlap=0.5)
        r = m.busco_synteny(d, state, results, ["X", "Y"], args)
        p = r["pairs"][0]
        bad = []
        want = {"C": 2, "R": 2, "H": 1, "O": 2}
        if p["cats"] != want:
            bad.append("categories %s, expected %s" % (p["cats"], want))
        if p["shared_single"] != 7 or p["dup_collinear"] != 1:
            bad.append("shared %d (7), duplicated collinear %d (1)" % (p["shared_single"], p["dup_collinear"]))
        rows = {}
        with open(os.path.join(d, "busco", "busco_synteny.tsv")) as f:
            hdr = f.readline().rstrip("\n").split("\t")
            for line in f:
                v = dict(zip(hdr, line.rstrip("\n").split("\t")))
                rows[v["busco_id"]] = v["X__Y"]
        exp = {"b1": "C", "b2": "C", "b3": "R", "b4": "R", "b5": "H", "b6": "O", "b7": "Dc", "b8": "-", "b9": "-",
               "b10": "O"}
        for k, v in exp.items():
            if rows.get(k) != v:
                bad.append("%s: %s, expected %s" % (k, rows.get(k), v))
        gx = [g for g in r["genomes"] if g["genome"] == "X"][0]
        if gx["counts"] != {"S": 7, "D": 1, "F": 1, "M": 1} or gx["n"] != 10:
            bad.append("X counts %s n %d" % (gx["counts"], gx["n"]))
        # X complete BUSCOs in a block: b1 b2 b3 b4 b5 b7 (b6, b10 outside)
        if gx["in_blocks_any"] != 6:
            bad.append("X complete in blocks %d, expected 6" % gx["in_blocks_any"])
        if r["single_all"] != 7 or r["core"] != 2:
            bad.append("single in all %d (7), core %d (2)" % (r["single_all"], r["core"]))
        with open(os.path.join(d, "busco", "X.syntenic_busco.bed")) as f:
            bed = [l.split("\t")[3] for l in f]
        if sorted(set(bed)) != ["b1", "b2", "b3", "b4", "b5", "b7"]:
            bad.append("BED of X: %s" % sorted(set(bed)))
        if bad:
            print("\n".join(bad))
            return 1
        print("BUSCO categories: collinear 2, other location 2, one side 1, outside 2, duplicated collinear 1: OK")
        return 0
    finally:
        shutil.rmtree(d, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Refit the original MAFFT alignments after exclusions. No resampling."""
import argparse
import csv
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import mumsyn as m


def run(phylo, screen, dest):
    with screen.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == len(set(r["locus"] for r in rows)) == 50
    names = ["hg38", "panTro6", "gorGor6", "rheMac10", "mm39"]
    parser = argparse.ArgumentParser()
    m.add_tree_args(parser)
    args = parser.parse_args(["--outgroup", "mm39", "--iqtree-model", "GTR+G", "--bootstrap", "1000",
                              "--seed", "37", "--tree-methods", "concat,bpp", "--bpp-mode", "A01,A00",
                              "--bpp-runs", "2", "--bpp-burnin", "5000", "--bpp-sampfreq", "2",
                              "--bpp-nsample", "20000"])
    tools = m.tree_tools(args, names, ["concat", "bpp"])
    dest.mkdir(parents=True, exist_ok=False)
    for subset in ["no_long_alternative", "all_expected_found"]:
        ids = [r["locus"] for r in rows if int(r["searches_with_other_80_80"]) == 0 and
               (subset == "no_long_alternative" or
                (r["self_found_of_5"], r["forward_found_of_4"], r["return_found_of_4"]) == ("5", "4", "4"))]
        print("SUBSET", subset, len(ids), "dropped", [r["locus"] for r in rows if r["locus"] not in ids], flush=True)
        if len(ids) < 2:
            raise ValueError("Insufficient supported loci")
        out = dest / subset
        out.mkdir()
        args.out = str(out)
        (out / "kept.txt").write_text("\n".join(ids) + "\n")
        parts = m.alignment_files(str(phylo / "loci"), ids)
        assert all(set(block) == set(names) and len(set(map(len, block.values()))) == 1 for block in parts)
        records = [(s, "".join(block[s] for block in parts)) for s in names]
        aln = str(out / "concat.aln.fa")
        m.write_fasta(aln, records)
        ml = m.run_concat_iqtree(args, tools["iqtree"], aln, None, names, str(out), 4)
        bpp = m.run_bpp(args, tools["bpp"], ids, str(phylo / "loci"), names, str(out), 4, ml)
        (out / "result.json").write_text(json.dumps(dict(concat=ml, bpp=bpp), indent=2))
        splits, tips = m.tree_splits(ml["newick"])
        b_splits, b_tips = m.tree_splits(bpp["newick"])
        assert tips == b_tips == set(names)
        row = dict(subset=subset, loci=len(ids), **m.alignment_stats(records), iqtree=ml["newick"],
                   bpp=bpp["A01"]["map_tree"], pp=bpp["A01"]["map_pp"], rf=len(splits ^ b_splits),
                   min_ess=bpp["A00"]["min_ess"], max_run_diff=bpp["A00"]["max_run_diff"])
        print("REBUILT", json.dumps(row), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("phylo", type=Path)
    p.add_argument("screen", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    run(a.phylo.resolve(), a.screen, a.out.resolve())

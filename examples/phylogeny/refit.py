#!/usr/bin/env python3
"""Refit the original MAFFT alignments after exclusions. No resampling."""
import argparse
import csv
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import mumsyn as m


def run(phylo, screen, dest, fixed_priors=False):
    with screen.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    # IDs are assigned afresh on each run. The standard run uses some of the
    # same IDs for different windows, so require the actual strict coordinates.
    reference = Path(__file__).resolve().parent / "tables" / "strict-intervals.tsv"
    with reference.open() as f:
        truth = list(csv.DictReader(f, delimiter="\t"))
    expected = sorted((r["locus"], r["assembly"], int(r["start"]), int(r["end"]), r["strand"])
                      for r in truth)
    with (phylo / "loci.tsv").open() as f:
        observed = []
        for r in csv.DictReader(f, delimiter="\t"):
            chrom, _, offset = r["sequence"].partition("_")
            if chrom != "chrX":
                raise ValueError("Expected chromosome X")
            shift = int(offset or "0")
            observed.append((r["locus"], r["species"], shift + int(r["start"]),
                             shift + int(r["end"]), r["strand"]))
    if sorted(observed) != expected or len(observed) != 250:
        raise ValueError("Locus coordinates differ from the published strict run")
    if len(rows) != 50 or {r["locus"] for r in rows} != {r["locus"] for r in truth}:
        raise ValueError("The screen must cover the 50 published strict loci")
    names = ["hg38", "panTro6", "gorGor6", "rheMac10", "mm39"]
    parser = argparse.ArgumentParser()
    m.add_tree_args(parser)
    args = parser.parse_args(["--outgroup", "mm39", "--iqtree-model", "GTR+G", "--bootstrap", "1000",
                              "--seed", "37", "--tree-methods", "concat,bpp", "--bpp-mode", "A01,A00",
                              "--bpp-runs", "2", "--bpp-burnin", "5000", "--bpp-sampfreq", "2",
                              "--bpp-nsample", "20000"])
    if fixed_priors:
        # Refit A00 alone, holding topology and both priors at the full-set values.
        args.tree_methods = "bpp"
        args.bpp_mode = "A00"
        args.bpp_tree = "((((hg38,panTro6),gorGor6),rheMac10),mm39);"
    tools = m.tree_tools(args, names, ["bpp"] if fixed_priors else ["concat", "bpp"])
    dest.mkdir(parents=True, exist_ok=False)
    subsets = ["no_long_alternative", "all_expected_found"]
    if fixed_priors:
        subsets.insert(0, "strict")
    for subset in subsets:
        ids = [r["locus"] for r in rows if subset == "strict" or (int(r["searches_with_other_80_80"]) == 0 and
               (subset == "no_long_alternative" or
                (r["self_found_of_5"], r["forward_found_of_4"], r["return_found_of_4"]) == ("5", "4", "4")))]
        print("SUBSET", subset, len(ids), "dropped", [r["locus"] for r in rows if r["locus"] not in ids], flush=True)
        if len(ids) < 2:
            raise ValueError("Insufficient supported loci")
        out = dest / subset
        out.mkdir()
        args.out = str(out)
        (out / "kept.txt").write_text("\n".join(ids) + "\n")
        parts = m.alignment_files(str(phylo / "loci"), ids)
        assert all(set(block) == set(names) and len(set(map(len, block.values()))) == 1 for block in parts)
        if fixed_priors:
            fit = m.run_bpp(args, tools["bpp"], ids, str(phylo / "loci"), names, str(out), 4, None)
            if subset == "strict":
                args.bpp_thetaprior = fit["thetaprior"]
                args.bpp_tauprior = fit["tauprior"]
            assert (args.bpp_thetaprior, args.bpp_tauprior) == (fit["thetaprior"], fit["tauprior"])
            root = next(p for p in fit["A00"]["params"] if p["param"] == "tau" and p["n"] == 5)
            row = dict(subset=subset, loci=len(ids), thetaprior=fit["thetaprior"], tauprior=fit["tauprior"],
                       root_mean=root["mean"], low=root["hpd"][0], high=root["hpd"][1],
                       min_ess=fit["A00"]["min_ess"], max_run_diff=fit["A00"]["max_run_diff"])
            (out / "result.json").write_text(json.dumps(fit, indent=2))
            print("FIXED", json.dumps(row), flush=True)
            continue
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
    p.add_argument("--fixed-priors", action="store_true", help="Run A00 only on all three sets with shared priors")
    a = p.parse_args()
    run(a.phylo.resolve(), a.screen, a.out.resolve(), a.fixed_priors)

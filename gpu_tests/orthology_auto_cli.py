#!/usr/bin/env python3
"""Exercise standalone and tree auto screening with an installed GenoAstra."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_table(path, records):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(records)


def signature(folder):
    return {p.relative_to(folder): hashlib.sha256(p.read_bytes()).digest()
            for p in folder.rglob("*") if p.is_file()}


def check_report(folder, candidates, duplicates):
    ids = {r["locus"] for r in candidates}
    kept = ids - duplicates
    info = json.loads((folder / "summary.json").read_text())
    assert info["mode"] == "auto" and info["retained"] == len(kept), info
    decisions = rows(folder / "decisions.tsv")
    assert len(decisions) == len(ids)
    assert {r["locus"]: (r["reason"], r["kept"]) for r in decisions} == {
        lid: ("kept", "1") if lid in kept else ("competing", "0") for lid in ids}
    calls = rows(folder / "calls.tsv")
    statuses = {(r["locus"], r["query"]): r["status"] for r in calls}
    assert len(calls) == len(statuses) and all(statuses.values())
    assert set(statuses) == {(lid, query) for lid in ids for query in "BCD"}
    searches = rows(folder / "searches.tsv")
    assert len(searches) == 10 * len(ids)
    assert {r["locus"] for r in searches if r["other_unplaced"] == "1"} == ids & duplicates
    return statuses


def main(exe):
    exe = str(Path(shutil.which(exe) or exe).resolve())
    with tempfile.TemporaryDirectory(prefix="ortho-auto-") as td:
        root = Path(td)
        phy = root / "run" / "phylo"
        report = root / "run" / "orthology"
        common = ["-o", "run", "--tree-ref", "A", "-t", "2",
                  "--block-gap", "20000", "--min-block", "5000"]
        sampling = ["--loci", "24", "--locus-len", "1000", "--seed", "73",
                    "--locus-min-gap", "500"]
        tree = [*sampling, "--tree-methods", "concat", "--tree-msa", "concat",
                "--outgroup", "D", "--iqtree-model", "GTR+G", "--bootstrap", "0",
                "--formats", "svg"]

        def run(sub, args, fail=False):
            cmd = [exe, sub, *common, *args]
            proc = subprocess.run(cmd, cwd=root, text=True, stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT)
            if (proc.returncode != 0) != fail or proc.returncode < 0:
                raise AssertionError(f"{cmd} exited {proc.returncode}\n{proc.stdout[-3000:]}")

        rng = random.Random(137)
        ancestor = rng.choices("ACGT", k=220000)
        genomes = {}
        for i, species in enumerate("ABCD"):
            seq = ancestor.copy()
            for k in rng.sample(range(len(seq)), i * 2300):
                seq[k] = rng.choice("ACGT".replace(seq[k], ""))
            genomes[species] = "".join(seq)
            (root / (species + ".fa")).write_text(f">chr{species}\n{genomes[species]}\n")
        run("run", [*tree, "--strict-loci", "--aligner", "minimap2", "--preset", "asm10",
                    "--pairs", "ref", "--filter", "1", *(s + "=" + s + ".fa" for s in genomes)])
        original = signature(phy)
        candidates = rows(phy / "loci.tsv")
        b = [r for r in candidates if r["species"] == "B"]
        assert len(b) == 24 and len(candidates) == 96
        # Add copies absent from the delta, without changing the aligned chromosome.
        duplicates = {r["locus"] for r in b[:6]}
        with gzip.open(root / "full assembly.fa.gz", "wt") as out:
            out.write(">chrB\n" + genomes["B"].lower() + "\n")
            for r in b[:6]:
                seq = genomes["B"][int(r["start"]) - 1:int(r["end"])]
                out.write(f">aux_{r['locus']}\n{seq}\n")
        extra = ["--orthology-fasta", "B=full assembly.fa.gz"]
        audit = [*extra, "--candidates", "run/phylo/loci.tsv"]
        run("orthology", audit)
        statuses = check_report(report, candidates, duplicates)
        retained = [r for r in candidates if r["locus"] not in duplicates]
        assert rows(report / "loci.tsv") == retained
        assert {p.stem for p in (report / "loci").glob("*.fa")} == {r["locus"] for r in b[6:]}
        for r in b[6:]:
            fa = Path("loci") / (r["locus"] + ".fa")
            assert (report / fa).read_bytes() == (phy / fa).read_bytes()
        saved = signature(report)
        run("orthology", audit, fail=True)
        assert signature(report) == saved and signature(phy) == original

        # Replay a subset without renumbering either the rejected or the retained IDs.
        subset_ids = {b[i]["locus"] for i in (2, 9, 22)}
        subset = [r for r in candidates if r["locus"] in subset_ids]
        write_table(root / "subset.tsv", subset)
        opts = [*extra, "--candidates", "subset.tsv", "--output-dir"]
        run("orthology", [*opts, "subset"])
        check_report(root / "subset", subset, duplicates)
        assert rows(root / "subset" / "loci.tsv") == [r for r in subset if r["locus"] not in duplicates]
        # Shift one query by one base. The span and FASTA bounds remain valid.
        shifted = [dict(r) for r in subset]
        query = next(r for r in shifted if r["species"] == "B" and r["locus"] not in duplicates)
        for key in ("start", "end"):
            query[key] = str(int(query[key]) + 1)
        write_table(root / "subset.tsv", shifted)
        run("orthology", [*opts, "invalid"], fail=True)
        assert not (root / "invalid" / "summary.json").exists()

        rejected = [r for r in candidates if r["locus"] in duplicates]
        write_table(root / "subset.tsv", rejected)
        run("orthology", [*opts, "none"])
        check_report(root / "none", rejected, duplicates)
        assert not rows(root / "none" / "loci.tsv")
        assert not list((root / "none" / "loci").glob("*.fa"))
        assert signature(phy) == original and signature(report) == saved

        # Resample from alignments and compare all per-species classifications.
        run("orthology", [*sampling, *extra, "--output-dir", "sampled"])
        assert check_report(root / "sampled", candidates, duplicates) == statuses
        assert rows(root / "sampled" / "loci.tsv") == retained
        assert signature(phy) == original
        run("tree", [*tree, "--orthology", "auto", *extra])
        assert check_report(phy / "orthology", candidates, duplicates) == statuses
        assert rows(phy / "loci.tsv") == retained
        assert json.loads((phy / "tree.json").read_text())["loci"] == 18
        assert signature(report) == saved
        fixed = tree[2:]  # replace --loci 24 with the full, pre-selection table
        run("tree", [*fixed, "--candidates", "run/orthology/candidates.tsv", "--orthology", "auto", *extra])
        assert check_report(phy / "orthology", candidates, duplicates) == statuses
        meta = json.loads((phy / "tree.json").read_text())
        assert meta["requested_loci"] == 24 and meta["loci"] == 18
        assert meta["orthology"]["candidate_table"]["sha256"] == hashlib.sha256(
            (report / "candidates.tsv").read_bytes()).hexdigest()
        print("ORTHOLOGY_AUTO_CLI", json.dumps(dict(candidates=24, competing=6, retained=18,
                                                     calls=len(statuses), zero_retained=True)))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "genoastra")

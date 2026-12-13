"""Characterize the gpu27 sampler using deterministic, synthetic three-genome fixtures.

Usage: python3 -B copy_audit.py /path/to/GenoAstra/scripts/mumsyn.py
Raw and filtered alignments are handcrafted, not outputs of an aligner. The
experiments isolate the sampler and are not estimates of genomic error rates.
"""
import argparse
import contextlib
import csv
import hashlib
import importlib.util
import io
from itertools import product
from pathlib import Path
import random
import sys
import tempfile
from types import SimpleNamespace


L = 1000
REF = "".join(random.Random(738).choices("ACGT", k=L))
CASES = {
    # expected acceptance of A:a1 in gpu27
    "unique": True,
    "two_full": False,
    "second_filtered_out": True,
    "second_split_500_500": True,
    "two_references_one_target": True,
    "second_absent_from_both_deltas": True,
    "same_record_twice": False,
}


def rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def variant(step):
    return "".join("CGTA"["ACGT".index(x)] if i % step == 0 else x
                   for i, x in enumerate(REF, 1))


def set_up(m, out, case, reverse, swapped):
    # The C outgroup only covers A:a1. A:a2 may compete for B:b1 but can
    # never be sampled on its own, regardless of seed or draw order.
    orient = rc if reverse else lambda x: x
    genomes = {"A": {"a1": REF}, "B": {"b1": orient(variant(100))}, "C": {"c1": variant(50)}}
    primary = ("a1", "b1", 1, L)
    raw, filt = [primary], [primary]
    if case == "same_record_twice":
        raw.append(primary)
        filt.append(primary)
    elif case == "two_references_one_target":
        genomes["A"]["a2"] = variant(125)
        raw.append(("a2", "b1", 1, L))
        filt = list(raw)
    elif case.startswith("second_") or case == "two_full":
        genomes["B"]["b2"] = orient(variant(80))
        if case == "second_split_500_500":
            raw.extend([("a1", "b2", 1, L//2), ("a1", "b2", L//2 + 1, L)])
        elif case != "second_absent_from_both_deltas":
            raw.append(("a1", "b2", 1, L))
        if case != "second_filtered_out":
            filt = list(raw)
    state = {"genomes": [], "pairs": []}
    for name, contigs in genomes.items():
        path = out / (name + ".fa")
        path.write_text("".join(">" + k + "\n" + v + "\n" for k, v in contigs.items()))
        state["genomes"].append(dict(name=name, path=str(path), seqs=m.index_fasta(path),
                                     file=m.file_record(str(path))))
    def delta(query, blocks, extension):
        order = [query, "A"] if swapped else ["A", query]
        if order not in state["pairs"]:
            state["pairs"].append(order)
        path = out / "pairs" / ("__".join(order) + extension)
        with path.open("w") as f:
            f.write("%s.fa %s.fa\nNUCMER\n" % tuple(order))
            for a, b, start, end in blocks:
                seq = genomes[query][b]
                neg = reverse and query == "B"
                if neg:
                    seq = rc(seq)
                errors = sum(x != y for x, y in zip(genomes["A"][a][start-1:end], seq[start-1:end]))
                x, y = (L+1-start, L+1-end) if neg else (start, end)
                if swapped:
                    a, b, start, end, x, y = b, a, min(x, y), max(x, y), end if neg else start, start if neg else end
                f.write(f">{a} {b} {L} {L}\n{start} {end} {x} {y} {errors} {errors} 0\n0\n")
    for ext, blocks in [(".delta", raw), (".filter.delta", filt)]:
        delta("B", blocks, ext)
        delta("C", [("a1", "c1", 1, L)], ext)
    return state, genomes


def run_case(m, case, strict, reverse, swapped):
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        (out / "pairs").mkdir()
        (out / "phylo").mkdir()
        state, genomes = set_up(m, out, case, reverse, swapped)
        args = SimpleNamespace(out=tmp, tree_ref="A", seed=37, loci=1, locus_len=L,
                               max_n_frac=0, strict_loci=strict, locus_min_gap=0)
        m._tree_inputs(tmp, state, "A", building=True)
        log = io.StringIO()
        with contextlib.redirect_stderr(log):
            try:
                m.sample_loci(state, args, str(out / "phylo"))
            except SystemExit as e:
                if e.code != 1 or "error: no locus found" not in log.getvalue():
                    raise RuntimeError(log.getvalue()) from e
                return False
        with (out / "phylo" / "loci.tsv").open() as f:
            rows = {row["species"]: row for row in csv.DictReader(f, delimiter="\t")}
        assert set(rows) == {"A", "B", "C"}
        assert rows["A"]["sequence"] == "a1" and rows["B"]["sequence"] == "b1"
        assert rows["B"]["strand"] == ("-" if reverse else "+")
        assert all((r["start"], r["end"]) == ("1", str(L)) for r in rows.values())
        seq = dict(m.read_fasta_str(out / "phylo" / "loci" / "locus_0001.fa"))
        assert seq == {"A": REF, "B": variant(100), "C": genomes["C"]["c1"]}
        return True


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("program", nargs="?", type=Path,
                        default=Path(__file__).resolve().parents[2]/"scripts"/"mumsyn.py")
    program = parser.parse_args().program.resolve()
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(program.parent))
    spec = importlib.util.spec_from_file_location("mumsyn", program)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    print("program_sha256", hashlib.sha256(program.read_bytes()).hexdigest(), file=sys.stderr)
    print("case\tstandard_accepted_of_4\tstrict_accepted_of_4")
    for case, expected in CASES.items():
        counts = []
        for strict in (False, True):
            results = [run_case(module, case, strict, rev, swap)
                       for rev, swap in product((False, True), repeat=2)]
            assert results == [expected] * 4, (case, strict, results)
            counts.append(sum(results))
        print(case, *counts, sep="\t")

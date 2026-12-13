"""Independent oracle only for copy_audit.py fixtures, not a genome-scale caller.

Counts distinct contigs with full-length gapless support in raw and filtered
delta, and tests both strands by exhaustive comparison of the fixture FASTAs.
All contigs are exactly one window long in these toy data.
"""
import argparse
from collections import defaultdict
from itertools import product
from pathlib import Path
import sys
import tempfile
from copy_audit import CASES, L, rc, set_up


def main(m, case, reverse, swapped):
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        (out / "pairs").mkdir()
        _, genomes = set_up(m, out, case, reverse, swapped)
        pair = "B__A" if swapped else "A__B"
        def check(ext, chained=False, back=False):
            blocks = m.parse_delta_full(out / "pairs" / (pair + ext))
            target = defaultdict(set)
            for b in blocks:
                left, right = (b.r, b.s1, b.e1), (b.q, b.s2, b.e2)
                x, y = (right, left) if swapped != back else (left, right)
                if x[0] != ("b1" if back else "a1"):
                    continue
                a, z = sorted(x[1:])
                if abs(y[2] - y[1]) != z - a:
                    continue
                if not chained and (a != 1 or z != L):
                    continue
                strand = -1 if (x[2]-x[1])*(y[2]-y[1]) < 0 else 1
                diagonal = y[1] - strand*x[1]
                target[y[0], strand, diagonal].update(range(a, z+1))
            return len({name for (name, strand, diagonal), s in target.items() if len(s) == L})
        def scan(x, y):
            def dist(k):
                return sum(i != j for i,j in zip(x,k))
            # No universal identity cutoff is implied. This includes all deliberately
            # introduced variants (<=18 substitutions vs the candidate) and excludes random DNA.
            return sum(min(dist(k),dist(rc(k))) <= 20 for k in y.values())
        return (check(".filter.delta"),check(".delta"), check(".delta",True),
                check(".delta", True, True), scan(genomes["A"]["a1"],genomes["B"]),
                scan(genomes["B"]["b1"],genomes["A"]))


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("program", type=Path)
    program=parser.parse_args().program.resolve()
    sys.path.insert(0,str(program.parent))
    import mumsyn as m
    print("case","filter_full","raw_full","raw_chain","raw_back_chain","fasta","fasta_back",sep="\t")
    for case in CASES:
        rows={main(m,case,r,s) for r,s in product((False,True),repeat=2)}
        assert len(rows) == 1
        row=rows.pop()
        assert (max(row)==1) == (case in ("unique","same_record_twice"))
        print(case,*row,sep="\t")

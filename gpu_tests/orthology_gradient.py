#!/usr/bin/env python3
"""Measure how BLAST seeding, masking and the identity threshold affect recovery.
The labels count planted full-length duplicates, including copies below the cutoff.
"""
import json
from pathlib import Path
import random
import sys
import tempfile
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import genoastra_orthology as o


def main():
    rng = random.Random(421927)
    levels = (100, 95, 90, 85, 82, 80, 78, 75, 70, 0)
    n = 30
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        paths = dict(A=d/'A.fa', B=d/'B.fa')
        refs, queries, cases = [], [], []
        for similarity in levels:
            for i in range(n):
                s = ''.join(rng.choices("ACGT", k=1000))
                chrom = 'c%d' % len(cases)
                refs.append('>'+chrom+'\n'+s)
                queries.append(refs[-1])
                if similarity:
                    v = list(s)
                    for pos in rng.sample(range(1000), (100-similarity)*10):
                        v[pos] = rng.choice('ACGT'.replace(v[pos],''))
                    alt = ''.join(v)
                    if i%2:
                        alt = alt.translate(str.maketrans('ACGT','TGCA'))[::-1]
                    queries.append('>extra_'+chrom+'\n'+alt)
                regions = {sp:(chrom,1,1000,'+',100) for sp in paths}
                cases.append((regions,[(sp,s) for sp in paths]))
        for sp, seqs in zip(paths,(refs,queries)):
            paths[sp].write_text('\n'.join(seqs)+'\n')
        stats = {}
        for cutoff in (80, 75):
            labels = o.screen(cases,paths,'A',d/str(cutoff),threads=2,identity=cutoff)
            counts = {}
            for i, level in enumerate(levels):
                block = labels[n*i:n*(i+1)]
                assert len(block)==n and 'unsupported' not in block
                counts[level] = block.count('competing')
            stats[cutoff]=counts
            assert counts[100]==n and counts[0]==0
        assert all(stats[75][p]>=stats[80][p] for p in levels)
        print("DIVERGENCE",json.dumps(dict(n=n, seed=421927, competing=stats)))


if __name__ == "__main__":
    main()

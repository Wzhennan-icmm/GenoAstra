#!/usr/bin/env python3
"""Pairwise coverage and divergence, using unambiguous shared sites only."""
from pathlib import Path
import sys,csv
import numpy as np
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base),str(Path('scripts').resolve())]
import mumsyn as ga,fit
data,dest=map(Path,sys.argv[1:3])
dest.mkdir(exist_ok=True,parents=True)
codes={r['species']:r['code'] for r in csv.DictReader(open(base/'panel.tsv'),delimiter='\t')}
pairs=[];stats=[]
for panel in ('all','joint','backbone','gibbon','papionini','platyrrhini','strepsirrhini'):
    aln=[(codes[k],np.frombuffer(s.encode('ascii'),dtype=np.uint8)) for k,s in ga.read_fasta_str(data/panel/'alignment.fa')]
    q=[]
    for i,(c,x) in enumerate(aln):
        assert np.isin(x,list(b'ACGT-')).all()
        for d,y in aln[:i]:
            good=(x!=45)&(y!=45)
            n=int(good.sum())
            assert n>0
            diff=int(np.count_nonzero((x!=y)&good))
            q.append([panel,c,d,n,diff,round(diff/n,7)])
    pairs.extend(q)
    far=max(q,key=lambda r:r[-1])
    row=[panel,len(q),min(a[3] for a in q),round(float(np.median([a[-1] for a in q])),7),far[1],far[2],far[-1],sum(a[-1]>.10 for a in q)]
    stats.append(row)
    print('DIST',*row)
fit.write(dest/'pairwise.tsv','panel code_1 code_2 shared_sites differences p_distance'.split(),pairs)
fit.write(dest/'divergence.tsv','panel pairs minimum_shared_sites median_p most_distant_1 most_distant_2 maximum_p over_10pct'.split(),stats)

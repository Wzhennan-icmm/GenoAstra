#!/usr/bin/env python3
"""Single-window IQ-TREE gene trees. Preserve callable star loci as unresolved."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import gzip,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'conflict'))
import conflict_trees as ct
def run(src,dst,j,n):
    g=src.name
    assert ct.IQ
    ct.alignment=ct.fasta(src/'alignment.fa')
    ct.loci=ct.read(src/'loci.tsv')
    work=[(i,r) for i,r in enumerate(ct.loci,1) if (i-1)%n==j]
    dst.mkdir(exist_ok=True,parents=True)
    cnt=0
    with gzip.open(dst/(g+'.'+str(j)+'.gz'),'wt') as f,ThreadPoolExecutor(4) as pool:
        for z in pool.map(ct.infer,work):
            row,raw,binary,shrunk=z
            print(*row,raw or '-',sep='\t',file=f)
            cnt+=bool(raw)
    print('GENES',g,j,len(work),cnt)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]))

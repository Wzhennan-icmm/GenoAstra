#!/usr/bin/env python3
"""A separate chromosome 1 tiling experiment with the same mapping filters."""
import anchors as core
import gzip,sys
from pathlib import Path

def dense(path):
    with gzip.open(path,'rb') as fh,open('candidates.fa','w') as out:
        for chrom,seq in core.records(fh):
            if chrom!='NC_000001.11':continue
            assert len(seq)==248956422
            n=0
            for k in range(0,len(seq)-2999,3000):
                b=seq[k:k+3000].upper()
                if b.count(b'N') or any(x not in b'ACGT' for x in b):continue
                out.write('>chr1_'+str(k+1)+'\n'+b.decode()+'\n')
                n+=1
            assert n>70000
            print('chr1 tiles',n,flush=True)
            return {'chr1':chrom}
    raise ValueError('Wrong chromosome or assembly')

if __name__=='__main__':
    core.tile=dense
    original=core.ga.build_blocks
    def micro(alns,*unused):
        return original(alns,18000,7500,3)
    core.ga.build_blocks=micro
    for code in sys.argv[1:]:
        core.run(code)
        base=Path("collected")
        # Only coordinates are needed for this structural check.
        (base/(code+'.fa')).unlink()
        for ending in ['.anchors.tsv','.blocks.tsv']:
            p=base/(code+ending)
            with p.open('rb') as fi,gzip.open(str(p)+'.gz','wb') as fo:
                core.shutil.copyfileobj(fi,fo)
            p.unlink()

#!/usr/bin/env python3
"""Map new 3 kb windows outside the old 36 kb sampling segments."""
import sys,os,re,gzip
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import anchors
from anchors import records,W,MID

def tile(path):
    n=0
    names={}
    with gzip.open(path,'rb') as f,open('candidates.fa','w') as out:
        for chrom,seq in records(f):
            m=re.fullmatch(r'NC_0000(\d\d)\.\d+',chrom)
            if not m or not 1<=int(m[1])<=22:continue
            label='chr'+str(int(m[1]))
            names[label]=chrom
            for grid in range(100000,len(seq)-139000,140000):
              for t in [grid+41000,grid+74000,grid+107000]:
                best,win=-1,None
                for k in range(t,t+27000,3000):
                    b=seq[k:k+W]
                    if re.search(b'[^ACGTacgt]',b):continue
                    q=sum(b.count(x) for x in b'ACGT')+sum(b[MID:W-MID].count(x) for x in b'ACGT')
                    if q>best:best,win=q,k
                if best<2250:continue
                out.write('>'+label+'_'+str(win+1)+'\n'+seq[win:win+W].upper().decode()+'\n')
                n+=1
    print("GRCh38",n,names,flush=True)
    assert len(names)==22 and n>47000
    return names

if __name__=="__main__":
    assert not os.getenv('ARCHIVE')
    anchors.tile=tile
    for t in sys.argv[1:]:
        anchors.run(t)
        p=Path('collected')/(t+'.fa')
        with gzip.open(str(p)+'.gz','wb',compresslevel=2) as f:f.write(p.read_bytes())
        p.unlink()

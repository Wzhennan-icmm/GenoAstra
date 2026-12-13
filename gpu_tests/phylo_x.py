#!/usr/bin/env python3
"""Extract the five X chromosomes from MD5-verified UCSC FASTA archives."""
import concurrent.futures
import gzip
import hashlib
from pathlib import Path
import subprocess
import sys
sys.path.insert(0, 'examples/mammals')
from align import MD5, valid

def prepare(db):
    src = Path(db + '.fa.gz')
    for host in ['hgdownload.soe.ucsc.edu','hgdownload-euro.soe.ucsc.edu']:
        if valid(src, db):
            break
        url = f'https://{host}/goldenPath/{db}/bigZips/{src}'
        ret = subprocess.run(['curl','-fsSL','--retry','2','--max-time','540','--connect-timeout','20','-o',str(src),url])
        if not ret.returncode and valid(src,db):
            break
    else:
        raise ValueError(db)
    print('MD5 OK',db,MD5[db],flush=True)
    seq=bytearray()
    keep=False
    with gzip.open(src,'rb') as f:
        for line in f:
            if line.startswith(b'>'):
                if keep: break
                keep=line[1:].split()[0]==b'chrX'
            elif keep:
                seq.extend(line.strip().upper())
    assert len(seq)>100_000_000
    # Nonoverlapping query tiles bound minimap2 working sets. Header offset is zero-based.
    tile = len(seq) if db=='hg38' else 250_000
    with Path('x',db+'.fa').open('wb') as out:
        for start in range(0,len(seq),tile):
            header = 'chrX' if db=='hg38' else 'chrX_'+str(start)
            out.write(('>'+header+'\n').encode())
            block=seq[start:start+tile]
            for i in range(0,len(block),100):
                out.write(block[i:i+100]+b'\n')
    print(db,len(seq),hashlib.sha256(seq).hexdigest(),flush=True)

if __name__=='__main__':
    Path('x').mkdir(exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        list(pool.map(prepare,MD5))

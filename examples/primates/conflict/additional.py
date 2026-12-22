#!/usr/bin/env python3
"""Map five public assembly records from the 255-entry inventory to the original queries."""
import csv,subprocess,sys,gzip,os,shutil
from pathlib import Path
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base))
import anchors
def entries():
    return {r['code']:r for r in csv.DictReader((Path(__file__).parent/'additional.tsv').open(),delimiter='\t')}
if __name__=='__main__':
    k=sys.argv[1]
    t=entries()[k]
    fasta,digest=anchors.download(t)
    assert fasta.stat().st_size==int(t['bytes'])
    out=Path('extra');out.mkdir(exist_ok=True)
    with open('aln.paf','w') as f:
        subprocess.run(['minimap2','-x','asm20','-k15','-w16','-I8G','-t3','-N20','-p0.55','-c','--cs=long',str(fasta),'queries.fa'],stdout=f,check=True)
    anchors.select(out,k,digest,fasta,None,{})
    a=out/(k+'.fa')
    with gzip.open(str(a)+'.gz','wb') as f:f.write(a.read_bytes())
    a.unlink()
    print('PASS',k,t['species'],digest)

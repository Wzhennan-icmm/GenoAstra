#!/usr/bin/env python3
"""Retrieve and verify the public primary chromosomes of one study species."""
import csv,hashlib,subprocess,sys
from pathlib import Path
base=Path(__file__).resolve().parent
def get(url,name):
    subprocess.run(['curl','--retry','5','--retry-all-errors','--connect-timeout','30','-fsSL',url,'-o',name],check=True)
def digest(p,alg):
    h=hashlib.new(alg)
    with open(p,'rb') as src:
        for x in iter(lambda:src.read(2**20),b''):h.update(x)
    return h.hexdigest()
def scan(c):
    r=next(r for r in csv.DictReader(open(base/'panel.tsv'),delimiter='\t') if r['code']==c)
    url=r['url']
    parent=url.rsplit('/',1)[0]
    prefix=url[:-len('_genomic.fna.gz')]
    out=Path('index')
    for d in (out,Path('multi'),Path('markers')): d.mkdir(exist_ok=True)
    get(parent+'/md5checksums.txt','checksums')
    get(prefix+'_assembly_report.txt','report')
    files={l.split()[1].split('/')[-1]:l.split()[0] for l in open('checksums') if len(l.split())==2}
    name=url.split('/')[-1]
    expected=files[name]
    report=name.replace('_genomic.fna.gz','_assembly_report.txt')
    assert digest('report','md5')==files[report]
    group=[]; total=0
    for l in open('report'):
        if l.startswith('#'):continue
        row=l.rstrip().split('\t')
        sn,role,label,typ,gb,_,rs,unit,n=row[:9]
        if typ in ('Mitochondrion','Plastid') or unit not in ['Primary Assembly','Primary Assembly Unit']: continue
        total+=int(n)
        if gb in ('VSMJ02000020.1','VSMJ02000021.1'):
            label={'VSMJ02000020.1':'20A','VSMJ02000021.1':'20B'}[gb]
        elif role!='assembled-molecule' or typ not in ['Chromosome','Linkage Group']:continue
        sid=rs if r['accession'].startswith('GCF') else gb
        if any(label==a[2] for a in group): raise ValueError((sn,label,group))
        assert sid!='na'
        group.append([c,sid,label,n])
    print('TRACK',c,len(group),sum(int(r[-1]) for r in group),total,[r[2] for r in group],flush=True)
    assert len(group)>=17 and sum(int(r[-1]) for r in group)>2_000_000_000
    tab=''.join('\t'.join(r)+'\n' for r in group)
    (out/(c+'.tsv')).write_text(tab)
    Path('multi/chromosomes.tsv').write_text('code\tsequence\tchromosome\tlength\n'+tab)
    get(url,'dna.gz')
    assert digest('dna.gz','md5')==expected
    with open(out/(c+'.hash'),'w') as f:
        print(c,expected,digest('dna.gz','sha256'),Path('dna.gz').stat().st_size,total,files[report],sep='\t',file=f)
    subprocess.run(['./markers21','scan',c,'dna.gz'],check=True)
    for t in [Path(c+'.bin'),Path('markers',c+'.counts')]: t.rename(out/t.name)
if __name__=='__main__':scan(sys.argv[1])

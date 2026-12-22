#!/usr/bin/env python3
"""Project five additional assemblies while retaining the 55-taxon alignment verbatim."""
from pathlib import Path
from collections import Counter
import csv,sys,gzip,numpy as np
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base/'multispecies'),str(base)]
import joint as j
from additional import entries
j.data,panels,hold,out=map(Path,sys.argv[1:5])
j.out=out;out.mkdir(parents=True)
j.db={};j.called=Counter();j.count=Counter();j.human=set();j.info=[];j.results=[]
j.panel={a['code']:a for a in j.tsv(j.base/'panel.tsv')}
j.registry={a['code']:a for a in j.tsv(j.base/'assemblies.tsv')}
j.reps={c for c,row in j.registry.items() if c!='Hsap' and row['selected_ncbi_level'] in ('Chromosome','Complete Genome')}
j.read_tips()
original=list(j.panel)
added=entries()
j.panel.update(added)
check=[]
for code,rec in added.items():
    qc=j.file(code+'.qc').read_text().split()
    assert qc[0]==code and qc[1]==rec['bytes']
    seq={}
    with gzip.open(j.file(code+'.fa.gz'),'rt') as f:
        for k in f:
            assert k.startswith('>')
            seq[k.strip()[1:]]=next(f).strip().encode()
    assert len(seq)==int(qc[5]) and seq.keys()<=j.db['Hsap'].keys() and all(len(x)==900 for x in seq.values())
    j.db[code]=seq
    check.append([code,rec['species'],rec['accession'],*qc[1:]])
j.write(out/'sources.tsv','code species accession bytes md5 hits candidate_unique eligible blocks chained reverse'.split(),check)
def same_columns():
    old=panels/'all'
    sg=out/'sixty';sg.mkdir()
    start={n:s for n,s in j.ga.read_fasta_str(old/'alignment.fa')}
    rows=j.tsv(old/'loci.tsv');counts=Counter();tmp=[]
    for r in rows:
        k=r['anchor']
        x=np.array([np.frombuffer(j.db[t].get(k,b'-'*900),dtype='u1') for t in j.panel])
        keep=(x[:55]!=45).mean(axis=0)>=.70
        x=x[:,keep]
        assert x.shape==(60,int(r['length']))
        available=[t for t in j.panel if k in j.db[t]]
        counts.update(available);r['callable_taxa']=len(available)
        tmp.append(x)
    a=np.concatenate(tmp,axis=1);assert a.shape==(60,343199)
    samples=[(j.panel[t]['species'],s.tobytes().decode()) for t,s in zip(j.panel,a)]
    assert dict(samples[:55])==start
    j.ga.write_fasta(sg/'alignment.fa',samples)
    j.write(sg/'loci.tsv',list(rows[0]),[list(r.values()) for r in rows])
    j.write(sg/'taxa.tsv','code species callable_loci callable_bases'.split(),[[t,j.panel[t]['species'],counts[t],int((s!=45).sum())] for t,s in zip(j.panel,a)])
    print('VERIFY identical 55 tips, appended taxa',[(t,counts[t]) for t in added])
same_columns()
j.dist={}
def complete(name,src,tips):
    rows=j.tsv(src/'loci.tsv')
    j.dist.update({r['anchor']:int(r['nearest_old_start_bp']) for r in rows})
    keys=[r['anchor'] for r in rows if all(r['anchor'] in j.db[t] for t in tips)]
    assert len(keys)>165
    j.alignment(name,tips,keys,False)
for tag,supp,new in [('gibbon3',['Nann'],'plusN'),('papionini3',['Ppap','Tgel'],'plusP')]:
    tips=[r['code'] for r in j.tsv(panels/tag/'taxa.tsv')]+supp
    complete(new,panels/tag,tips)
    complete(new+'Check',hold/tag,tips)
complete('plusM',panels/'all','Mmul Mfas Mnem Mcyc Mthi Panu'.split())
j.write(out/'summary.tsv','panel tips loci chromosomes sites variable informative min_pair_bp min_callable_loci nearest_old_start_bp min_chained_species'.split(),j.results)

#!/usr/bin/env python3
"""Reselect loci using exclusively FASTA files with an exact inventory match."""
from pathlib import Path
import sys
import prep,sites
from design import groups,panel,outgroups
from sites import ds,ct
def run(src,dst):
    alt={r['code'] for r in prep.read(Path(__file__).with_name('mirrors.tsv'))}
    inv={k:r for k,r in prep.inventory().items() if r['bytes']!='-' and r['code'] not in alt}
    assert len(set(r['accession'] for r in inv.values()))==32
    for (g,t),r in inv.items():
        assert (src/g/(t+'.verified')).read_text().split()[3:6]==[r['bytes'],r['md5'],r['sha256']]
    prep.inventory=lambda:inv
    rows=[]
    for g in groups:
        p=dst/g;prep.build(g,src/g,p)
        x={t:sites.np.frombuffer(seq.encode(),sites.np.uint8) for t,seq in ct.fasta(p/'alignment.fa').items()}
        loci=ct.read(p/'loci.tsv')
        for o in outgroups[g]:
            if o not in x:continue
            order=panel(g,'primary')[:3]+[o]
            rec=sites.records(x,loci,order)
            for m in ['all','tv']:
                row=dict(group=g,mask=m,P1=order[0],P2=order[1],P3=order[2],O=o,**ds.contrast(rec,m,0))
                rows.append(row)
    for m in ['all','tv']:
        ds.holm([r for r in rows if r['mask']==m],'p_flip','holm')
    ds.save(dst,'matched',rows)
    for r in rows:
        if r['O'] in ('Tgel','Hleu','Hmol','Late'):print('EXACT',*map(ds.fmt,r.values()))
if __name__=='__main__':run(*map(Path,sys.argv[1:]))

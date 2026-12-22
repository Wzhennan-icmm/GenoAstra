#!/usr/bin/env python3
"""Exploratory matched contrasts to localize the signal. Selected after the focal D scan."""
from pathlib import Path
from sites import ds,ct,records,np
from design import groups,outgroups
import sys
def targets(g):
    if g=='bab':
        for x in ['Purs','Pkin','Panu','Ppap','Pham']:
            yield 'yellow_swap','Pcyn','YC2',x
        for x in ['Panu','Ppap','Pham']:
            yield 'north','Purs','Pkin',x
            for y in ['Pcyn','YC2']:yield 'north','Purs',y,x
    else:
        for x in ['Ncon','Nleu','Ngab','Nann']:yield 'siki_swap','Nsik','NS2',x
        for x in ['Nsik','NS2','Nleu']:
            for y in ['Ngab','Nann']:yield 'clade',x,y,'Ncon'
        for x in ['Nsik','NS2']:
            for y in ['Ngab','Nann','Ncon']:yield 'white_cheek','Nleu',x,y
        for x in ['Nsik','NS2','Nleu','Ncon']:yield 'buff_cheek','Ngab','Nann',x
def run(src,dst):
    rows=[]
    for g in groups:
        p=src/g;dst.mkdir(parents=True,exist_ok=True)
        x={t:np.frombuffer(seq.encode(),np.uint8) for t,seq in ct.fasta(p/'alignment.fa').items()}
        loci=ct.read(p/'loci.tsv')
        for name,a,b,c in targets(g):
            for o in outgroups[g][:2]:
                rec=records(x,loci,(a,b,c,o))
                for mode in ['all','tv']:
                    rows.append(dict(group=g,test=name,mask=mode,P1=a,P2=b,P3=c,O=o,**ds.contrast(rec,mode,0)))
    for m in ['all','tv']:
        fam=[r for r in rows if r['mask']==m]
        assert len(fam)==68
        ds.holm(fam,'p_flip','holm')
    ds.save(dst,'relatives',rows)
    for r in rows:
        if r['O'] in ('Tgel','Hleu') and r['mask']=='all' or r['holm']<.05:
            print('REL',*(ds.fmt(r[k]) for k in 'test mask P1 P2 P3 O ABBA BABA D p_flip holm'.split()))
if __name__=='__main__':run(*map(Path,sys.argv[1:]))

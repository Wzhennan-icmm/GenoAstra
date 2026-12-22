#!/usr/bin/env python3
"""Exploratory matched contrasts to localize the signal. Selected after the focal D scan."""
from pathlib import Path
from sites import ds,ct,records,np
from design import groups,outgroups
import sys
def run(src,dst):
    dst.mkdir(exist_ok=True,parents=True)
    rows=[];paired=[]
    for g,orders in [('bab',['Pcyn YC2 Panu','Pcyn YC2 Pham','Pcyn YC2 Ppap','Pcyn YC2 Purs','Pcyn YC2 Pkin']),
                    ('ape',['Ngab Nann Nleu','Ngab Nann Nsik','Ngab Nann NS2','Nleu Nsik Ncon','Nleu NS2 Ncon'])]:
        p=src/g
        x={t:np.frombuffer(seq.encode(),np.uint8) for t,seq in ct.fasta(p/'alignment.fa').items()}
        loci=ct.read(p/'loci.tsv')
        for trio in orders:
            a,b,c=trio.split()
            for o in outgroups[g]:
                rec=records(x,loci,(a,b,c,o))
                for m in ['all','tv']:
                    rows.append(dict(group=g,mask=m,P1=a,P2=b,P3=c,O=o,**ds.contrast(rec,m,0)))
        for quartet in (['Ngab Nann Nleu Nsik','Ngab Nann Nleu NS2'] if g=='ape' else ['Pcyn YC2 Panu Pham','Pcyn YC2 Panu Ppap']):
            a,b,c,d=quartet.split()
            rec=records(x,loci,(a,b,c,d))
            for m in ['all','tv']:
                paired.append(dict(group=g,mask=m,P1=a,P2=b,P3=c,P4=d,**ds.contrast(rec,m,0)))
    for m in ['all','tv']:
        fam=[r for r in rows if r['mask']==m]
        assert len(fam)==125
        ds.holm(fam,'p_flip','holm125')
        ds.holm([r for r in paired if r['mask']==m],'p_flip','holm4')
        for a,b,c in sorted(set((r['P1'],r['P2'],r['P3']) for r in fam)):
            s=[r for r in fam if [r['P1'],r['P2'],r['P3']]==[a,b,c]]
            print('RANGE',m,a,b,c,min(r['D'] for r in s),max(r['D'] for r in s),sum(r['holm125']<.05 for r in s),len(s),max(r['holm125'] for r in s))
            if c in ('Panu','Nleu'):
                for r in s:print('EXT',m,c,*(ds.fmt(r[k]) for k in 'O ABBA BABA D SE_chr p_flip holm125'.split()))
    for r in paired:print('DIFF',*map(ds.fmt,r.values()))
    ds.save(dst,'external',rows);ds.save(dst,'unrooted',paired)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))

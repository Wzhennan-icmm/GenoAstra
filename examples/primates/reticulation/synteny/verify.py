#!/usr/bin/env python3
"""Independent checks on the coordinate tables for the published figure."""
import csv,gzip
from pathlib import Path
from collections import defaultdict
from itertools import groupby
D=Path(__file__).resolve().parent/'results'
codes='Panu Purs Pkin Pcyn Nleu Nsik Nann Ngab Ncon'.split()
def table(name):
    p=D/name
    with (gzip.open(p,'rt') if name.endswith('.gz') else open(p)) as f:
        yield from csv.DictReader(f,delimiter='\t')
def check():
    totals={r['code']:r for r in table('totals.tsv')}
    assert list(totals)==codes
    by=defaultdict(list)
    spans=defaultdict(int)
    markers=0
    B={}
    for k,g in groupby(table('blocks.tsv.gz'),lambda r:r['block']):
        g=list(g)
        assert [r['code'] for r in g]==codes
        assert k not in B and len({r['markers'] for r in g})==1
        assert g[0]['strand']=='+' and int(g[0]['markers'])>=6
        B[k]=g
        markers+=int(g[0]['markers'])
        for r in g:
            x,y=int(r['start']),int(r['end'])
            assert 1<=x<=y and y-x+1>=5000 and r['strand'] in '+-'
            by[r['code'],r['sequence']].append((x,y))
            spans[r['code']]+=y-x+1
    for a in by.values():
        a.sort()
        assert all(j<k for (i,j),(k,l) in zip(a,a[1:]))
    for c,t in totals.items():
        assert int(t['span_bp'])==spans[c] and int(t['blocks'])==len(B) and int(t['markers'])==markers
    chrseq={r['sequence']:(r['code'],r['chromosome'],int(r['length'])) for r in table('chromosomes.tsv')}
    for c in ('Panu','Nleu'):
        assert {s for g,s in by if g==c}=={s for s,(g,_,_) in chrseq.items() if g==c}
        assert all(by[c,s][-1][1]<=size for s,(g,_,size) in chrseq.items() if g==c)
    seen=set()
    for line in table('ribbons.tsv'):
        ids=line['members'].split(',')
        assert int(line['blocks'])==len(ids)>=5 and not seen.intersection(ids)
        seen.update(ids)
        for j,c,tag in [(0,'Panu','A'),(4,'Nleu','B')]:
            intervals=[B[k][j] for k in ids]
            assert all(r['sequence']==line[c] for r in intervals)
            assert min(int(r['start']) for r in intervals)==int(line['start_'+tag])
            assert max(int(r['end']) for r in intervals)==int(line['end_'+tag])
        assert all(B[k][4]['strand']==line['strand'] for k in ids)
    detail=defaultdict(list)
    for r in table('detail.tsv'):
        c=r['code']; k=r['block']
        assert k in seen
        assert all(r[i]==v for i,v in B[k][codes.index(c)].items())
        detail[c].append(r)
    assert set(detail)==set(codes)
    for c,a in detail.items():
        assert len({(r['sequence'],r['strand']) for r in a})==1
        assert [r['block'] for r in a]==[r['block'] for r in detail[codes[0]]]
    counts=defaultdict(int)
    groups=defaultdict(int)
    for k,g in B.items():
        for minimum in (5000,10000,15000,20000):
            if min(int(r['end'])-int(r['start'])+1 for r in g)>=minimum:
                counts[minimum]+=1
        groups[chrseq[g[0]['sequence']][1],chrseq[g[4]['sequence']][1]]+=1
    print('Shared blocks by shortest span',dict(counts))
    print('Links',sorted(groups.items(),key=lambda x:-x[1])[:16])
    print('Panu 1',[(q,count) for (s,q),count in groups.items() if s=='1'])
    checked=set()
    for k,g in groupby(table('anchors.tsv.gz'),lambda r:r['block']):
        assert k in B and k not in checked
        checked.add(k)
        a=list(g)
        assert len(a)==int(B[k][0]['markers'])
        delta=[]
        for r in B[k]:
            p=[int(pt[r['code']]) for pt in a]
            assert min(p)==int(r['start']) and max(p)+20==int(r['end'])
            sign=1 if r['strand']=='+' else -1
            delta.append([sign*(y-x) for x,y in zip(p,p[1:])])
        for d in zip(*delta):
            assert min(d)>=21 and max(d)<=1500 and max(d)-min(d)<=100
    assert checked==set(B)
    print('VERIFIED blocks, markers, shown, detail:',len(B),markers,len(seen),len(detail['Panu']))
if __name__=='__main__': check()

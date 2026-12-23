#!/usr/bin/env python3
"""Verify physical membership of every published ribbon independently of the drawing code."""
from pathlib import Path
from xml.etree import ElementTree as ET
from collections import defaultdict,Counter
from itertools import combinations
import gzip,csv,sys
D=Path(sys.argv[1] if len(sys.argv)>1 else 'results')
def read(name):
    with (gzip.open(D/name,'rt') if name.endswith('.gz') else open(D/name)) as f:
        yield from csv.DictReader(f,delimiter='\t')
codes=[r['code'] for r in read('panel.tsv')]
assert len(set(codes))==len(codes)==9 and codes[0]=='Panu'
pairs={tuple((r['a'],r['b'])) for r in read('pairs.tsv') if int(r['blocks'])>0}
assert pairs==set(combinations(codes,2)) and len(pairs)==36
lengths={(r['code'],r['sequence']):int(r['length']) for r in read('chromosomes.tsv')}
assert len(lengths)==203
labels={(r['code'],r['sequence']):r['chromosome'] for r in read('chromosomes.tsv')}
layout={(r['code'],r['seq']):r for r in read('layout.tsv')}
assert set(layout)==set(lengths)
assert all(int(t['length'])==lengths[c] and t['chromosome']==labels[c] for c,t in layout.items())
assert [r['code'] for r in sorted([v for v in layout.values() if v['order']=='1'],key=lambda r:float(r['y']))]==codes
assert len({int(r['y']) for r in layout.values()})==9
totals={r['code']:r for r in read('summary.tsv')}
intervals=defaultdict(list)
b=defaultdict(dict)
for r in read('segments.tsv'):
    n,c,s=r['block'],r['code'],r['seq']
    x,y=int(r['start']),int(r['end'])
    assert c not in b[n] and 1<=x<y<=lengths[c,s] and y-x+1>=100000
    assert r['strand'] in ('+','-') and int(r['anchors'])>=5
    b[n][c]=r
    intervals[c,s].append((x,y))
for key,a in intervals.items():
    a.sort()
    assert all(y<u for (x,y),(u,v) in zip(a,a[1:]))
for c,t in totals.items():
    span=sum(y-x+1 for (code,s),a in intervals.items() if code==c for x,y in a)
    size=sum(n for (code,s),n in lengths.items() if c==code)
    assert int(t['union_span_bp'])==span and int(t['chromosome_bp'])==size
    assert abs(float(t['union_pct'])-100*span/size)<0.00001
    assert int(t['shown_blocks'])==int(t['total_blocks'])==len(b)
    empty=[labels[code,s] for code,s in lengths if code==c and (c,s) not in intervals]
    print('SUMMARY_ROW',c,size,span,round(100*span/size,2),empty)
paths={r.attrib['id']:r for r in ET.parse(D/'multi.svg').iter() if r.attrib.get('id','').startswith('block-')}
assert len(b)==len(paths)
display=defaultdict(list)
for r in read('displayed.tsv'):
    n,c,s=r['block'],r['code'],r['seq']
    assert all(r[k]==v for k,v in b[n][c].items())
    assert r['chromosome']==labels[c,s]
    # Each endpoint must use the physical layout of exactly this chromosome.
    loc=layout[c,s]
    for field,j in [('x_start',int(r['start'])-1),('x_end',int(r['end']))]:
        if r['strand']=='-': j=int(r['end']) if field=='x_start' else int(r['start'])-1
        fraction=j/lengths[c,s]
        if int(loc['reversed']):fraction=1-fraction
        expected=float(loc['x'])+fraction*float(loc['width'])
        assert abs(float(r[field])-expected)<.002
    display[n].append(r)
assert set(b)==set(display)
seen=set()
for n,a in display.items():
    assert [r['code'] for r in a]==codes
    key='block-'+a[0]['svg_number']
    assert key not in seen and all(r['svg_number']==a[0]['svg_number'] for r in a)
    seen.add(key)
    node=paths[key]
    assert node.attrib['d'].count(' C')==16 and node.attrib['d'].endswith(' Z')
    assert all(node.attrib['fill']==r['color'] for r in a)
    assert node[0].text.startswith(n+' ')
# Independently check order, orientation and span of common markers.
groups=defaultdict(list)
scanned=matched=0
for r in read('evidence.tsv.gz'):
    scanned+=1
    if int(r['pairs'])==36:matched+=1
    if r['block']=='.':continue
    assert int(r['pairs'])==36
    groups[r['block']].append(r)
assert set(groups)==set(b)
for n,rows in groups.items():
    rows.sort(key=lambda r:int(r['rank']))
    assert [int(r['rank']) for r in rows]==list(range(1,len(rows)+1))
    for c in codes:
        item=b[n][c]
        assert int(item['anchors'])==len(rows)
        positions=[]
        for r in rows:
            name,loc,sgn=r[c].rsplit(':',2)
            assert name==item['seq']
            assert ('+' if sgn==r['Panu'][-1] else '-')==item['strand']
            positions.append(int(loc))
        assert min(positions)==int(item['start']) and max(positions)+20==int(item['end'])
        sign=1 if item['strand']=='+' else -1
        assert all(21<=sign*(q-p)<=500000 for p,q in zip(positions,positions[1:]))
    sizes=[int(r['end'])-int(r['start'])+1 for r in b[n].values()]
    assert max(sizes)<=3*min(sizes)
print('VERIFIED',len(paths),'full nine-way paths,',sum(map(len,display.values())),'segments')
print('MARKERS',scanned,matched,sum(map(len,groups.values())))
for i in ['1','2','3','4','5','20A','20B']:
    a=[g for g in b.values() if labels['Panu',g['Panu']['seq']]==i]
    print('CHROMOSOME',i,len(a),{c:dict(Counter(labels[c,r[c]['seq']] for r in a)) for c in ('Ppap','Tgel','Nleu','Hleu','Ssyn','Hpil')})

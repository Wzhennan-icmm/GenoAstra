#!/usr/bin/env python3
"""Summarize exactly the rows visible in the karyotype atlas."""
from collections import defaultdict
from pathlib import Path
import csv,sys
out=Path(sys.argv[1])
def read(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
def total(intervals):
    end=length=0
    for x,y in sorted(intervals):
        length+=max(0,y-max(x-1,end))
        end=max(y,end)
    return length
lens={(r['code'],r['sequence']):int(r['length']) for r in read(out/'layout.tsv')}
groups=defaultdict(list)
for r in read(out/'displayed_blocks.tsv'):
    groups[r['code'],r['human_chr'],r['target_chr'],r['r'],r['q']].append(r)
rows=[]
for (t,h,c,a,b),bl in groups.items():
    loc=[(int(r['rs']),int(r['re'])) for r in bl]
    x=total(loc)
    y=total((int(r['qs']),int(r['qe'])) for r in bl)
    assert 0<x<=lens['Hsap',a] and 0<y<=lens[t,b]
    rows.append([t,h,c,a,b,len(bl),sum(int(r['n']) for r in bl),min(z[0] for z in loc),max(z[1] for z in loc),x,y])
with open(out/'links.tsv','w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow('code human_chr target_chr r q displayed_blocks anchors human_start1 human_end1 human_union_span_bp target_union_span_bp'.split())
    w.writerows(rows)
for row in rows:
    if row[0] in ('Ptro','Pabe') and row[1]=='2':print('PAIR',*row)
assert sum(r[5] for r in rows)==sum(int(r['displayed_blocks']) for r in read(out/'summary.tsv'))
print('PASS links',len(rows),'pairs',sum(r[5] for r in rows),'blocks')

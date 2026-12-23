#!/usr/bin/env python3
"""Render the autosomal projection and native nine-track detail from the table."""
import sys,csv,gzip,math
from collections import defaultdict
from pathlib import Path
from statistics import median
from itertools import groupby
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[3]/'scripts'))
sys.path.insert(0,str(here.parents[1]/'conflict'))
from drawing import Figure,ink,teal,slate,gold,blue,light
D=here/'results'
taxa=['Papio anubis','P. ursinus','P. kindae','P. cynocephalus','Nomascus leucogenys','N. siki','N. annamensis','N. gabriellae','N. concolor']
codes='Panu Purs Pkin Pcyn Nleu Nsik Nann Ngab Ncon'.split()
I=range(9)
def rows(path):
    with (gzip.open(path,'rt') if path.suffix=='.gz' else open(path)) as f:
        yield from csv.DictReader(f,delimiter='\t')
chrom={r['sequence']:(r['chromosome'],int(r['length']),r['code']) for r in rows(D/'chromosomes.tsv')}
ref,query=[[s for s in chrom if chrom[s][2]==c] for c in ('Panu','Nleu')]
ref.sort(key=lambda s: (int(chrom[s][0].rstrip('AB')),chrom[s][0]))
B={}; M={}
for n,g in groupby(rows(D/'blocks.tsv.gz'),key=lambda r:int(r['block'])):
    g=list(g)
    assert [r['code'] for r in g]==codes
    B[n]=[(r['sequence'],int(r['start']),int(r['end']),r['strand']) for r in g]
    M[n]=int(g[0]['markers'])
    assert len(set(r['markers'] for r in g))==1 and M[n]>=6
    assert all(y-x+1>=5000 for s,x,y,t in B[n])
def extent(ns,i):
    return min(B[n][i][1] for n in ns),max(B[n][i][2] for n in ns)
# Each overview ribbon is a group on the two chromosome axes. No merging of the underlying blocks.
by=defaultdict(list)
for n,b in B.items():
    by[b[0][0],b[4][0],b[4][3]].append(n)
def tracts(ns):
    run=[]
    for n in sorted(ns,key=lambda n:B[n][0][1]):
        if run:
            b,a=B[run[-1]],B[n]
            dx=a[0][1]-b[0][2]
            dy=(a[4][1]-b[4][2]) if a[4][3]=='+' else (b[4][1]-a[4][2])
            if min(dx,dy)<0 or max(dx,dy)>3000000 or abs(dx-dy)>1000000:
                yield run
                run=[]
        run.append(n)
    yield run
T=[run for ns in by.values() for run in tracts(ns) if len(run)>=5]
shown={n for t in T for n in t}
assert len(shown)==sum(map(len,T))
print('Overview',len(B),len(shown),len(T),sum(M.values()))
def rank(n):
    return ref.index(B[n][0][0])+B[n][0][1]/chrom[B[n][0][0]][1]
query.sort(key=lambda s:median(rank(n) for n in B if B[n][4][0]==s))
rev={s for s in query if sum(1 if b[4][3]=='-' else -1 for b in B.values() if b[4][0]==s)>0}
print('Reversed',len(rev),[chrom[s][0] for s in query if s in rev])
# Group blocks that occupy the same original record in every assembly.
local=defaultdict(list)
for n in sorted(shown):
    b=B[n]
    local[tuple((s,t) for s,x,y,t in b)].append(n)
def regions(ns):
    run=[]
    for n in sorted(ns,key=lambda n:B[n][0][1]):
        if run:
            b,a=B[run[-1]],B[n]
            gaps=[(x-b[i][2]) if t=='+' else (b[i][1]-y) for i,(s,x,y,t) in enumerate(a)]
            if min(gaps)<0 or max(gaps)>40000:
                yield run
                run=[]
        run.append(n)
    yield run
def score(ns):
    return (sum(min(y-x+1 for s,x,y,t in B[n]) for n in ns),-ns[0])
Z=max((r for ns in local.values() for r in regions(ns) if len(r)>=3),key=score)
print('Detail',Z,score(Z),sum(M[n] for n in Z))
print('Native',[(B[Z[0]][i][0],*extent(Z,i),B[Z[0]][i][3]) for i in I])
print('Top pair counts',sorted([(len(ns),chrom[s][0],chrom[q][0],t) for (s,q,t),ns in by.items()],reverse=True)[:10])
palette=['#14677D','#D98439','#5A62AB','#22A28B','#CA5677','#4487BD','#9A7724','#137776','#AD609D','#84A748','#D26145','#3478A0','#8E60B7','#D5A03A','#20876D','#C45558','#4361A2','#68A798','#A66845','#405783','#C6749B']
colors=dict(zip(ref,palette))
W=1640
left,right=50,W-50
gap=12
def pad(s): return 36 if s in ref and chrom[s][0] in ('19','20A') else gap
scale=min((right-left-gap*(len(row)-1))/sum(chrom[s][1] for s in row) for row in (ref,query))
x0={}
for row in (ref,query):
    x=(W-sum(pad(s) for s in row[:-1])-sum(chrom[s][1]*scale for s in row))/2
    for s in row:
        x0[s]=x
        x+=chrom[s][1]*scale+pad(s)
def pos(s,x):
    return x0[s]+scale*(chrom[s][1]-x if s in rev else x)
def interval(ns,i):
    s=B[ns[0]][i][0]
    a,b=extent(ns,i)
    return sorted([pos(s,a-1),pos(s,b)])
f=Figure(W,1440,'GENOASTRA   /   CASE 3   ·   COMPARATIVE GENOMICS',
         'Shared synteny in baboons and crested gibbons',
         f'4 Papio and 5 Nomascus genomes     ·     {len(B):,} collinear blocks     ·     {sum(M.values()):,} shared markers     ·     5 kb minimum span per genome')
def band(l,r,u,v,y,z,col,alpha):
    d=(z-y)*.49
    f.v.add(f'<path d="M{l:.2f},{y} C{l:.2f},{y+d:.2f} {u:.2f},{z-d:.2f} {u:.2f},{z} L{v:.2f},{z} C{v:.2f},{z-d:.2f} {r:.2f},{y+d:.2f} {r:.2f},{y} Z" fill="{col}" opacity="{alpha}"/>')
def panel(y,a,t):
    f.box(44,y-27,37,37,ink)
    f.txt(62,y,a,23,'white','middle',True)
    f.txt(98,y,t,26,ink,b=True)
def ruler(x,y,w,l):
    f.line(x,y,x+w,y,ink,2)
    for u in (x,x+w): f.line(u,y-5,u,y+5,ink,2)
    f.txt(x+w+12,y+6,l,18,ink)
panel(185,'A','Chromosomal distribution of nine-way blocks')
f.txt(1592,184,'Ribbon color follows the olive baboon chromosome',19,slate,'end')
f.txt(50,236,taxa[0],22,ink,b=True,i=True)
f.txt(245,236,'Olive baboon',19,slate)
ruler(1430,229,1e8*scale,'100 Mb')
ya,yb=299,601
for t in sorted(T,key=lambda ns:-abs(sum(interval(ns,0))-sum(interval(ns,4)))):
    band(*interval(t,0),*interval(t,4),ya,yb,colors[B[t[0]][0][0]],.57)
for s in ref+query:
    w=chrom[s][1]*scale
    top=s in ref
    f.box(x0[s],ya-17 if top else yb,w,17,colors[s] if top else '#DCE5EB')
    f.txt(x0[s]+w/2,ya-26 if top else yb+42,chrom[s][0]+('′' if s in rev else ''),17,ink,'middle',True)
for t in T:
    x,y=interval(t,4)
    f.box(x,yb,max(.35,y-x),17,colors[B[t[0]][0][0]])
for i,y,dy in [(0,ya-9,-1),(4,yb+8,1)]:
    x=sum(interval(Z,i))/2
    f.dot(x,y,7,'white',ink)
    f.dot(x,y,3,ink)
f.txt(50,684,taxa[4],22,ink,b=True,i=True)
f.txt(353,684,'Northern white-cheeked gibbon',19,slate)
f.txt(1325,684,'′  Reversed for display',19,slate,'end')
f.dot(1372,677,7,'white',ink)
f.dot(1372,677,3,ink)
f.txt(1394,684,'Region in panel B',19,slate)
f.txt(50,726,f'{len(T):,} ribbons summarize {len(shown):,} of {len(B):,} blocks. Each ribbon spans at least five blocks on the two chromosome tracks and includes intervening gaps.',18,slate)
f.line(44,753,1595,753)
panel(802,'B','A conserved interval in all nine assemblies')
f.txt(1590,801,f'{len(Z)} blocks     ·     {sum(M[n] for n in Z):,} shared markers',20,teal,'end',True)
xs,xe=348,1225
length=max(extent(Z,i)[1]-extent(Z,i)[0]+1 for i in I)
sc=(xe-xs)/length
zz=['#196C8E','#41A998','#DE9543','#B34C70','#7667B2','#418DC0','#94AD56','#D2654B','#15817F']
f.txt(50,857,'Species',18,slate,b=True)
f.txt(1276,857,'Sequence and native range (bp)',18,slate,b=True)
f.txt(348,857,'Block order and shared markers',18,slate,b=True)
kb=next(z for z in [100,50,20,10,5,2,1] if z*1000*sc<=115)
ruler(1036,850,kb*1000*sc,str(kb)+' kb')
def span(n,i):
    s,x,y,t=B[n][i]
    l,r=extent(Z,i)
    return ((xs+(x-l)*sc,xs+(y-l+1)*sc) if t=='+' else (xs+(r-y)*sc,xs+(r-x+1)*sc))
def track(i): return 902+i*53
markers=[]
for row in rows(D/'anchors.tsv.gz'):
    if int(row['block'])>max(Z): break
    if int(row['block']) in Z: markers.append(row)
assert len(markers)==sum(M[n] for n in Z)
for i in range(8):
    for j,n in enumerate(Z):
        band(*span(n,i),*span(n,i+1),track(i)+8,track(i+1)-8,zz[j%len(zz)],.32)
for i in I:
    s,x,y,t=B[Z[0]][i]
    l,r=extent(Z,i)
    c=teal if i<4 else '#6253A1'
    yy=track(i)
    f.box(46,yy-14,5,28,c)
    f.txt(64,yy+7,taxa[i],20,ink,i=True)
    f.txt(316,yy+6,'+' if t=='+' else '−',20,c,'middle',True)
    f.line(xs,yy,xs+(r-l+1)*sc,yy,'#BDCDD5',4)
    for j,n in enumerate(Z):
        a,b=span(n,i)
        f.box(a,yy-9,b-a,18,zz[j%len(zz)])
    for row in markers:
        mid=int(row[codes[i]])+10
        xx=xs+sc*((mid-l+.5) if t=='+' else (r-mid+.5))
        f.line(xx,yy-9,xx,yy-2,'#FFFFFF',1.4)
    label=('   ·   chr '+chrom[s][0]) if i in (0,4) else ''
    f.txt(1276,yy-2,s+label,16,ink,b=True)
    f.txt(1276,yy+18,f'{l:,}–{r:,}',16,slate)
f.line(44,1365,1595,1365)
f.txt(47,1407,'Signs show orientation relative to P. anubis. Colors mark blocks, white ticks locate shared 21-mers and gray lines show gaps.',18,slate)
f.save(D/'synteny.svg')
with open(D/'detail.tsv','w') as out:
    print('block','code','species','sequence','start','end','strand','markers','color',sep='\t',file=out)
    for j,n in enumerate(Z):
        for i in I:
            print(n,codes[i],taxa[i],*B[n][i],M[n],zz[j%len(zz)],sep='\t',file=out)
with open(D/'ribbons.tsv','w') as out:
    print('ribbon','Panu','start_A','end_A','Nleu','start_B','end_B','strand','blocks','members',sep='\t',file=out)
    for j,t in enumerate(T,1):
        b=B[t[0]]
        print(j,b[0][0],*extent(t,0),b[4][0],*extent(t,4),b[4][3],len(t),','.join(map(str,t)),sep='\t',file=out)
with open(D/'layout.tsv','w') as out:
    print('code','sequence','chromosome','display','color',sep='\t',file=out)
    for s in ref+query:
        print(chrom[s][2],s,chrom[s][0],'-' if s in rev else '+',colors.get(s,'.'),sep='\t',file=out)

#!/usr/bin/env python3
"""Find runs of markers with the same order and orientation in all input genomes."""
from pathlib import Path
import bisect,csv,sys,itertools,gzip,collections
import numpy as np
from chains import codes,chrom,length,read,write
from collections import defaultdict
out=Path(sys.argv[1])
C=len(codes)
assert C>=2
P=C*(C-1)//2
indices={t:{s:i for i,s in enumerate(chrom[t])} for t in codes}
# An exact canonical marker must occur once on the assembled chromosomes of
# every genome. The orientation in the file is relative to the canonical word.
keys=[];records=[]
with gzip.open(out/'common.tsv.gz','rt') as f:
    for line in f:
        key,*values=line.strip().split('\t')
        assert len(values)==C
        records.append([tuple(map(int,t.split(':'))) for t in values])
        keys.append(int(key))
assert len(set(keys))==len(keys)>100
print('VERIFY common',len(keys),flush=True)
array=np.array(records,dtype=np.int64);del records
seq,pos,rev=(array[:,:,i] for i in range(3))
assert not np.any(rev>1)
for i,t in enumerate(codes):
    lens=np.array([length[t,s] for s in chrom[t]])
    assert ((pos[:,i]>=1)&(pos[:,i]+20<=lens[seq[:,i]])).all()
db=defaultdict(list)
for row in read(out/'links.tsv'):db[row['a'],row['b']].append(row)
support=np.zeros(len(keys),np.int32)
pairs=[]
detail={(r['a'],r['b']):r for r in read(out/'direct.tsv')}
for i,j in itertools.combinations(range(C),2):
    a,b=codes[i],codes[j]
    # Sweep on one axis. Both positions must lie in a single matching
    # GenoAstra chain with the correct relative orientation.
    packed=seq[:,i]*1000000000+pos[:,i]
    idx=np.argsort(packed);ordered=packed[idx]
    ok=np.zeros(len(keys),bool)
    for link in db[a,b]:
        offset=indices[a][link['r']]*1000000000
        lo,hi=ordered.searchsorted([offset+int(link['rs']),offset+int(link['re'])-19])
        v=idx[lo:hi]
        if not len(v):continue
        ok[v]|=((seq[v,j]==indices[b][link['q']])&(pos[v,j]>=int(link['qs']))&
                (pos[v,j]+20<=int(link['qe']))&((rev[v,i]^rev[v,j])==int(link['strand']=='-')))
    support+=ok
    r=detail[a,b]
    assert len(db[a,b])==int(r['blocks'])
    pairs.append([a,b,r['anchors'],r['runs'],r['blocks'],int(ok.sum())])
assert len(pairs)==P
usable=np.flatnonzero(support==P)
write(out/'pairs.tsv',f'a b anchors runs blocks contained{C} shared{C}',[r+[len(usable)] for r in pairs])
print(f'PASS matched on all {P} pairs',len(usable),collections.Counter(map(int,support)).most_common(6),flush=True)
sign=1-2*(rev^rev[:,0:1])
oriented=sign*pos
groups=defaultdict(list)
for x in usable:groups[(tuple(seq[x]),tuple(sign[x]))].append(int(x))
def build(gap):
    candidates=[]
    def finish(path):
        if len(path)<5:return
        sizes=oriented[path[-1]]-oriented[path[0]]+21
        if sizes.min()>=100000 and sizes.max()<=3*sizes.min():
            candidates.append((len(path),int(sizes.min()),path))
    for members in groups.values():
        path=[]
        for x in sorted(members,key=lambda k:pos[k,0]):
            if path:
                delta=oriented[x]-oriented[path[-1]]
                if (delta>=0).all() and (delta<21).any():continue
                if delta.min()<21 or delta.max()>gap:
                    finish(path);path=[]
            path.append(x)
        finish(path)
    # Do not draw a base twice on any track. Resolve interval conflicts using
    # seed count and then minimum span. Never use the input phylogeny here.
    used=defaultdict(list)
    retained=[]
    for n,size,path in sorted(candidates,key=lambda z:(-z[0],-z[1],keys[z[2][0]])):
        first,last=path[0],path[-1]
        tiles=[]
        for i,t in enumerate(codes):
            sc=chrom[t][seq[first,i]]
            x,y=sorted([int(pos[first,i]),int(pos[last,i])]); y+=20
            occupied=used[t,sc];loc=bisect.bisect_left(occupied,(x,y))
            if (loc and occupied[loc-1][1]>=x) or (loc<len(occupied) and occupied[loc][0]<=y):break
            tiles.append((t,sc,x,y,'+' if sign[first,i]==1 else '-',n))
        if len(tiles)!=C:continue
        for t,sc,x,y,_,_ in tiles:bisect.insort(used[t,sc],(x,y))
        retained.append((path,tiles))
    return sorted(retained,key=lambda p:(seq[p[0][0],0],pos[p[0][0],0]))
sensitivity=[]
for gap in [250000,500000,1000000]:
    selected=build(gap)
    spans=np.sum([[r[3]-r[2]+1 for r in t] for p,t in selected],axis=0) if selected else np.zeros(C)
    sensitivity.append([gap,len(selected),sum(len(p) for p,t in selected),*map(int,spans)])
    print('SUMMARY',*sensitivity[-1],flush=True)
    if gap==500000:main=selected
write(out/'sensitivity.tsv','max_step_bp blocks markers '+' '.join(codes),sensitivity)
assert len(main)>0
segments=[];relation={};evidence=[]
for i,(path,tiles) in enumerate(main,1):
    label=f'M{i:05d}'
    assert len(tiles)==C
    assert np.all((np.diff(oriented[path],axis=0)>=21)&(np.diff(oriented[path],axis=0)<=500000))
    for r in tiles:segments.append([label,*r])
    for j,x in enumerate(path,1):
        assert x not in relation and support[x]==P
        relation[x]=(label,j)
    evidence.append([label,len(path),keys[path[0]],keys[path[-1]],int(np.max(np.diff(oriented[path],axis=0)))])
write(out/'segments.tsv','block code seq start end strand anchors',segments)
write(out/'blocks.tsv','block anchors first_key last_key largest_step_bp',evidence)
with gzip.open(out/'evidence.tsv.gz','wt') as f:
    print('key','pairs','block','rank',*codes,sep='\t',file=f)
    for k,x in enumerate(keys):
        print(x,support[k],*relation.get(k,('.',0)),*[f"{chrom[t][seq[k,i]]}:{pos[k,i]}:{'-' if rev[k,i] else '+'}" for i,t in enumerate(codes)],sep='\t',file=f)
print('CONSENSUS',len(keys),len(usable),len(relation),len(main),len(segments))

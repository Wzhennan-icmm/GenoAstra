#!/usr/bin/env python3
"""A deliberately unresolved summary of repeatable unrooted splits, with an audit table."""
import gzip,sys
from collections import Counter
from pathlib import Path
from conflict_trees import read,write,parse,splits,key
root=Path(sys.argv[1])
def tree(p,m):return parse((root/'trees'/p/(m+'.nwk')).read_text())
def keys(t,tips):
    out=set()
    for s in splits(t):
        z=set(s.split(','))&tips
        if 1<len(z)<len(tips)-1:out.add(key(z,tips))
    assert len(out)==len(tips)-3
    return out
tips=tree('all','astral').leaves()
assert len(tips)==55
panel={}
for p in ['joint216','all','sixty']:
    for m in ['astral','concat','astral_sh50']:
        panel[p+'_'+m]=keys(tree(p,m),tips)
rng=set.intersection(*panel.values())
freq={}
for kind in ['estimate','integrated']:
    for i in range(1,5):
        path=root/'global'/kind/'fit/full216'/('C'+str(i))/'trees.nwk.gz'
        with gzip.open(path,'rt') as f:
            hist=Counter(line.strip() for line in f)
        assert sum(hist.values())==15000
        total=Counter()
        for t,n in hist.items():
            tr=parse(t)
            assert tr.leaves()==tips
            for k in keys(tr,tips):total[k]+=n
        freq[kind+str(i)]=total
rows=[];keep=set()
for k in sorted(set.union(*panel.values())):
    f=[hist[k]/15000 for hist in freq.values()]
    if k in rng and min(f)>=.95:keep.add(k)
    rows.append([k,*[int(k in z) for z in panel.values()],*[round(a,6) for a in f],round(min(f),6),round(max(f)-min(f),6),int(k in keep)])
    if k not in keep:print('OPEN',k,round(min(f),4),round(max(f),4),sum(k in z for z in panel.values()))
print('CORE',len(tips),len(rng),len(keep),len(rows))
write(root/'tables/shared_splits.tsv',['side',*panel.keys(),*freq.keys(),'minimum','range','retained'],rows)
# Suppress internal branches of the unrooted ASTRAL reference, preserving multifurcations.
ref=tree('all','astral')
def contract(t):
    if not t.children:return [t.label]
    children=[u for child in t.children for u in contract(child)]
    if t is ref or key(t.leaves(),tips) in keep:return ['('+','.join(children)+')']
    return children
summary=contract(ref)[0]+';'
assert set(splits(parse(summary)))==keep
(root/'tables/scaffold55.nwk').write_text(summary+'\n')

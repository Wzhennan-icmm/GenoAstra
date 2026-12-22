#!/usr/bin/env python3
"""Test preselected 256-window splits on other loci by fixed-tree likelihood resampling."""
from pathlib import Path
from collections import defaultdict
import csv,sys,shutil,subprocess
import numpy as np
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base),str(Path('scripts').resolve())]
import mumsyn as ga,fit
fit.ga=ga

def table(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
def label(side):
    codes={species[t] for t in side}
    return ','.join(min([sorted(codes),sorted(alltips-codes)],key=lambda q:(len(q),q)))
def component(x,y):
    if len(graph[x])==1:return x.name
    return '('+','.join(component(c,x) for c in graph[x] if c is not y)+')'
def newick(a,b,c,d):
    return '(('+a+','+b+'),'+c+','+d+');'
def choices():
    s,t=ga.tree_splits(original)
    assert len(t)==55
    root=ga.parse_newick(original)
    for n in ga.tree_nodes(root):
        if n.parent:
            graph[n].append(n.parent);graph[n.parent].append(n)
    assert all(len(v) in (1,3) for v in graph.values())
    trees=[fit.prune(root,t)+';']
    ids={}
    for n in ga.tree_nodes(root):
        p=n.parent
        if not p or len(graph[n])!=3:continue
        key=label(ga.tree_leaves(n))
        if key not in review:continue
        a,b=[component(c,n) for c in graph[n] if c is not p]
        c,d=[component(c,p) for c in graph[p] if c is not n]
        ids[key]=[(0,key)]
        for tree in [newick(a,c,b,d),newick(a,d,b,c)]:
            q,x=ga.tree_splits(tree)
            assert x==t and len(q^s)==2 and label(next(iter(s-q)))==key
            ids[key].append((len(trees),label(next(iter(q-s)))))
            trees.append(tree)
    assert set(ids)==review and len({frozenset(ga.tree_splits(q)[0]) for q in trees})==len(trees)
    return ids,trees

src,dest=map(Path,sys.argv[1:3])
dest.mkdir(exist_ok=False,parents=True)
species={r['species']:r['code'] for r in table(base/'panel.tsv')}
alltips=set(species.values())
original=(base/'results/current/all/tree.nwk').read_text().strip()
review={r['smaller_side'] for r in table(base/'results/split_support.tsv') if r['current']!='-' and
        (r['historical']=='0' or float(r['current'])<100 or '-' in (r['archive'],r['matched_current'],r['matched_archive']))}
graph=defaultdict(list)
groups,trees=choices()
print('VERIFY edges',len(groups),len(trees),flush=True)
(dest/'candidates.nwk').write_text('\n'.join(trees)+'\n')
exe=shutil.which('iqtree2') or shutil.which('iqtree')
cmd=[exe,'-s',str((src/'alignment.fa').resolve()),'-m','GTR+G4','-n','0','-z','candidates.nwk','-wsl','-nt','4','-seed','41399','-pre','scores','-redo']
with open(dest/'job.log','w') as f:
    print(*cmd,file=f,flush=True)
    subprocess.run(cmd,cwd=dest,check=True,stdout=f,stderr=subprocess.STDOUT)
loci=table(src/'loci.tsv')
starts=np.array([int(r['concat_start1'])-1 for r in loci])
ends=np.array([int(r['concat_end1']) for r in loci])
assert starts[0]==0 and np.all(starts[1:]==ends[:-1])
with open(dest/'scores.sitelh') as f:
    n,l=map(int,next(f).split())
    assert n==len(trees) and l==ends[-1],(n,len(trees),l,ends[-1])
    scores=[]
    for i in range(n):
        name,vals=next(f).strip().split(maxsplit=1)
        assert name.lower()=='tree'+str(i+1),name
        row=np.fromstring(vals,dtype=float,sep=' ')
        assert len(row)==l and np.isfinite(row).all()
        scores.append(np.add.reduceat(row,starts))
scores=np.array(scores).T
assert np.isfinite(scores).all() and len(loci)==384
fit.write(dest/'logL.tsv',['anchor','chr']+['tree'+str(i+1) for i in range(n)],
          [[r['anchor'],r['chr'],*np.round(row,6)] for r,row in zip(loci,scores)])
chrs=np.array([int(r['chr']) for r in loci])
jack=np.stack([scores[chrs!=x].sum(axis=0) for x in sorted(set(chrs))])
rng=np.random.default_rng(41263)
boot=rng.multinomial(len(loci),np.full(len(loci),1/len(loci)),size=10000)@scores
def weight(a):
    top=np.isclose(a,a.max(axis=1,keepdims=True),rtol=0,atol=1e-6)
    return (top/top.sum(axis=1,keepdims=True)).mean(axis=0)
output=[]
for key,group in groups.items():
    q=[i for i,_ in group]
    fr=weight(boot[:,q]);jk=weight(jack[:,q])
    ll=scores[:,q].sum(axis=0)
    for j,(i,s) in enumerate(group):
        output.append([key,i+1,s,round(ll[j]-ll.max(),4),round(fr[j],5),round(jk[j],5),len(jack)])
fit.write(dest/'neighbours.tsv','tested_split tree candidate_split delta_from_best locus_RELL leave_chromosome_out chromosomes'.split(),output)
print((dest/'neighbours.tsv').read_text(),flush=True)
print('PASS fixed NNI',len(groups),len(loci),len(jack))

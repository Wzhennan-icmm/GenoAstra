#!/usr/bin/env python3
"""Show the new ML tree, taxon recovery, and agreement with the previous ML tree."""
import sys,csv
from pathlib import Path
from collections import Counter
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base),str(Path('scripts').resolve())]
import mumsyn as ga,atlas,fit
from atlas import NAVY,SLATE,RULE
fit.ga=ga
def read(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
src,out=map(Path,sys.argv[1:3])
out.mkdir(exist_ok=True,parents=True)
p=src/'all'
panel={r['code']:r for r in read(base/'panel.tsv')}
taxa=set(panel)
name={t:r['species'] for t,r in panel.items()}
new=(p/'tree.nwk').read_text().strip()
prior=(base/'results/current/all/tree.nwk').read_text().strip()
s,t,u=fit.split_info(new)
a,b,v=fit.split_info(prior)
assert t==b==set(name.values()) and len(s)==len(a)==52
core={x for x in s&a if min(float(u[x]),float(v[x]))>=95}
def collapse(n):
    if not n.children:return n.name
    below=frozenset(ga.tree_leaves(n))
    side=below if min(t) not in below else t-below
    kids=','.join(collapse(k) for k in n.children)
    return '('+kids+')' if n.parent is None or side in core else kids
consensus=collapse(ga.parse_newick(new))+';'
assert tuple(ga.tree_splits(consensus))==(core,t)
(out/'replicated.nwk').write_text(consensus+'\n')
tree,note=atlas.order_tree(new,panel)
loci=read(p/'loci.tsv')
denom=Counter(int(r['chr']) for r in loci)
assert len(denom)==22 and len(loci)==384
m={r['code']:r for r in read(p/'taxa.tsv')}
match={r['code']:r for r in read(src/'joint/taxa.tsv')}
it=iter(l for l in open(p/'loci.phy') if l.strip())
counts={k:Counter() for k in panel}
for r in loci:
    n,l=map(int,next(it).split())
    assert int(r['length'])==l
    for i in range(n):
        tag,seq=next(it).split()
        counts[tag.split('^')[0]][int(r['chr'])]+=1
assert all(sum(counts[k].values())==int(m[k]['callable_loci']) for k in panel)
fit.write(out/'recovery.tsv',['code','species','callable384','callable72']+['chr'+str(i) for i in range(1,23)],
          [[k,name[k],m[k]['callable_loci'],match[k]['callable_loci'],*[counts[k][i] for i in range(1,23)]] for k in tree['keys']])
top,step=248,37
pos={k:top+step*j for j,k in enumerate(tree['keys'])}
end=top+len(pos)*step
teal='#006F63';red='#BF5029';gold='#A97006'
fig=atlas.SVG('Primate phylogeny across two samples of nuclear loci',
              f'55 species   /   384 new windows   /   {len(s&a)} of 52 splits also recovered from 256 earlier windows   /   {len(core)} supported at ≥95% in both trees',end+118)
for x,c,txt in [(36,teal,'Shared, both ≥95%'),(320,gold,'Shared, one or both <95%'),(675,red,'New tree only')]:
    fig.path(f'M{x} 129h38',c,6)
    fig.text(x+48,136,txt,20,c,True)
fig.text(983,136,'Locus recovery',20,SLATE,True)
for j in range(200):
    fig.rect(1165+2*j,115,2.1,23,atlas.heat(j/199))
for j in range(5):
    fig.text(1165+100*j,161,str(j*25)+'%',16,SLATE,anchor='middle')
for x,txt in [(36,'IQ-TREE  •  UFBoot (%)'),(556,'Code'),(641,'Species'),(989,'Human autosome')]:
    fig.text(x,187,txt,18,SLATE,True)
fig.text(1839,187,'Loci present',18,SLATE,True,'middle')
fig.text(1794,217,'/ 384',17,SLATE,True,'middle')
fig.text(1892,217,'/ 72',17,SLATE,True,'middle')
for i in range(1,23):
    fig.text(1000+34*(i-1),217,i,18,SLATE,True,'middle')
fig.path('M32 225H1930',RULE)
for j,k in enumerate(tree['keys']):
    y=pos[k]
    if j%2==1:fig.rect(549,y-18,1380,36,'#F4F7F8')
    fig.text(556,y+7,k,19,SLATE,True)
    fig.text(641,y+7,name[k].replace('_',' '),20,NAVY,style='font-style="italic"')
    for i in range(1,23):
        fig.rect(984+34*(i-1),y-17,32,34,atlas.heat(counts[k][i]/denom[i]))
    for x,jj in [(1794,m),(1892,match)]:
        fig.text(x,y+7,jj[k]['callable_loci'],19,NAVY,True,'middle')
seen=set()
def draw(n):
    x=round(534-495*n['depth']/tree['depth'],1)
    if not n['children']:return x,pos[n['keys'][0]]
    pts=[draw(i) for i in n['children']]
    y=round(sum(z[1] for z in pts)/len(pts),1)
    fig.path(f'M{x} {pts[0][1]}V{pts[-1][1]}',SLATE,2)
    for child,(xx,yy) in zip(n['children'],pts):
        if not child['children'] or not child['support']:
            fig.path(f'M{x} {yy}H{xx}',SLATE,1.8)
            continue
        sub=frozenset(name[k] for k in child['keys'])
        side=sub if min(t) not in sub else t-sub
        assert side in s and side not in seen and float(u[side])==float(child['support'])
        seen.add(side)
        col=teal if side in core else gold if side in a else red
        fig.path(f'M{x} {yy}H{xx}',col,3.4)
        label=f'{float(u[side]):g}'
        mid=(x+xx)/2
        sz=min(17,(xx-x-5)/(.6*len(label)))
        w=sz*len(label)*.59+3
        fig.rect(mid-w/2,yy-sz/2-1,w,sz+2,'white')
        fig.text(mid,yy+.35*sz,label,sz,col,True,'middle')
    return x,y
draw(tree)
assert seen==s
fig.path(f'M32 {end-6}H1930',RULE)
fig.text(36,end+28,note+'. Branch lengths omitted. Labels show support in the 384-window tree. Color compares the two ML estimates.',20,SLATE)
fig.text(36,end+63,'Each cell gives the fraction of selected windows recovered for a species on one human autosome. The last column refers to the nested 72-window panel.',20,SLATE)
fig.text(36,end+96,'GenoAstra  •  GRCh38.p14  •  Human-coordinate projections  •  GTR+G4  •  1,000 ultrafast bootstraps',18,NAVY,True)
fig.save(out/'stability.svg')
print('PASS replicated',len(core),len(s&a),'of',len(s),'strong in new',sum(float(x)>=95 for x in u.values()))

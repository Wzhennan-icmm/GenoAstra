#!/usr/bin/env python3
"""Compare matched unrooted trees and map CF results onto the ASTRAL cladogram."""
import sys,statistics,itertools
from pathlib import Path
from conflict_trees import parse,key,splits,read,write
from drawing import Figure,ink,slate,light,teal,gold,blue,purple
root=Path(sys.argv[1])
dest=root/'tables';dest.mkdir(parents=True,exist_ok=True)
names={r['code']:r['species'].replace('_',' ') for r in read(root/'data/sixty/taxa.tsv')}
meta=list(names)
assert len(meta)==60 and set(meta[-5:])==set('Mthi Mcyc Tgel Ppap Nann'.split())
assert len(set(names.values()))==60
def longtable(path,records):
    write(dest/path,list(records[0]),[list(r.values()) for r in records])
def tree(p,t):return parse((root/'trees'/p/(t+'.nwk')).read_text())
def reduce(tree,tips):
    assert tips<=tree.leaves()
    sides=[set(x.split(','))&tips for x in splits(tree)]
    rows={key(side,tips) for side in sides if 1<len(side)<len(tips)-1}
    assert len(rows)==len(tips)-3
    return rows
sets=['all','joint216','sixty','gibbon3','plusN','papionini3','plusP','plusM','platyrrhini3']
panels=[];cf=[];comparisons=[]
for p in sets:
    one,=read(root/'trees'/p/'rf.tsv')
    rows=read(root/'trees'/p/'concordance.tsv')
    pr=[r for r in rows if r['reference']=='astral']
    assert len(pr)==int(one['tips'])-3
    assert {r['side'] for r in pr}==set(splits(tree(p,'astral')))
    for k in ('gCF','sCF'):
        x=[float(r[k]) for r in pr]
        one['median_'+k]=round(statistics.median(x),3)
        one['min_'+k]=min(x)
    panels.append(one);cf+=rows
    print('RESULT',*one.values())
    for r in pr:
        if r['in_SH50']=='0' or r['concat_UFBoot']=='-' or float(r['gCF'])<32 or float(r['sCF'])<36:
            print('WEAK',p,*[r[k] for k in ['side','concat_UFBoot','in_SH50','pp1','q1','q2','q3','gCF','sCF']])
for x,y in [('all','sixty'),('joint216','sixty'),('joint216','all'),('gibbon3','plusN'),('papionini3','plusP'),('plusP','sixty'),('plusN','sixty'),('plusM','sixty'),('platyrrhini3','sixty')]:
    for t in ('astral','concat','astral_sh50'):
        a,b=tree(x,t),tree(y,t)
        tips=a.leaves()&b.leaves()
        u=reduce(a,tips);v=reduce(b,tips)
        row=[x,y,t,len(tips),len(u),len(u&v),len(u^v),'|'.join(sorted(u-v)) or '-','|'.join(sorted(v-u)) or '-']
        comparisons.append(row)
        print('PRUNE',*row)
longtable('datasets.tsv',panels)
longtable('concordance.tsv',cf)
write(dest/'matched.tsv','panel1 panel2 inference taxa available shared RF only_first only_second',comparisons)
def cladogram():
    A=tree('sixty','astral')
    tips=A.leaves()
    assert tips==set(names)
    table={r['side']:r for r in cf if r['reference']=='astral' and r['panel']=='sixty'}
    edges={};leaves={}
    def graph(n,parent=None):
        z=id(n)
        edges[z]=[]
        if not n.children:leaves[z]=n.label
        if parent is not None:
            edges[z].append(parent);edges[parent].append(z)
        for kid in n.children:graph(kid,z)
    graph(A)
    def clade(z,g):
        if z in leaves:return {leaves[z]}
        return set.union(*(clade(w,z) for w in edges[z] if w!=g))
    streps=set('Alan Pcoq Cmaj Cmed Mmur Lcat Psim Eruf Vrub Dmad Ogar'.split())
    (a,b),=[(z,g) for z in edges for g in edges[z] if clade(z,g)==streps]
    panel=panels[2]
    fig=Figure(1560,2020,'GENOASTRA    /    PHYLOGENOMICS                                        01     •     60 ASSEMBLIES',
      'Which branches survive a change of method?',
      f"ASTRAL-III from {panel['trees_used']} locus trees. Numbers link each internal branch to its quartet, gene and site support.")
    first=218;step=28
    fig.txt(40,178,'ASTRAL cladogram',21,ink,b=True)
    fig.txt(482,178,'Taxon',18,slate,b=True)
    fig.txt(740,178,'Code',18,slate,b=True)
    fig.line(833,155,833,1897)
    for x,t in [(874,'ID'),(960,'LPP'),(1046,'q₁'),(1161,'gCF'),(1328,'sCF'),(1441,'ML'),(1505,'SH')]:
        fig.txt(x,178,t,18,slate,'middle',True)
    def order(c):return min(meta.index(t) for t in c)
    def depth(z,g):return 0 if z in leaves else 1+max(depth(t,z) for t in edges[z] if t!=g)
    D=max(depth(a,b),depth(b,a))+1
    ids=[];ordered=[]
    def draw(z,g,level,tag=True):
        side=clade(z,g);x=36+level*418/D
        if z in leaves:
            k=leaves[z];y=first+len(ordered)*step;ordered.append(k)
            c=teal if k in meta[-5:] else ink
            if c==teal:fig.box(462,y-13,352,26,'#DFF3ED')
            fig.txt(476,y+6,names[k],17,c,b=c==teal,i=True)
            fig.txt(739,y+6,k,16,c if c==teal else slate,b=True)
            return 453,y
        kids=sorted([t for t in edges[z] if t!=g],key=lambda q:order(clade(q,z)))
        assert len(kids)==2
        row=key(side,tips);r=table[row];c=gold if r['concat_UFBoot']=='-' or r['in_SH50']=='0' else slate
        if tag:
            num=len(ids)+1;ids.append((num,r))
        ch=[draw(w,z,level+1) for w in kids]
        fig.line(x,ch[0][1],x,ch[1][1],slate,1.7)
        for end,h in ch:fig.line(x,h,end,h,slate,1.7)
        y=sum(t for _,t in ch)/2
        if tag:
            fig.box(x+2,y-10,24,20,'#FFF1E7' if c==gold else '#FFFFFF')
            fig.txt(x+14,y+5,f'{num:02}',14,c,'middle',True)
        return x,y
    x1,y1=draw(b,a,1);x2,y2=draw(a,b,1,False)
    fig.line(36,y1,36,y2,slate,2)
    fig.line(36,y1,x1,y1,slate,2);fig.line(36,y2,x2,y2,slate,2)
    assert len(ids)==len(table)==57 and set(ordered)==tips
    write(dest/'branch_ids.tsv','ID side species_on_smaller_side',[[i,r['side'],' | '.join(names[k] for k in r['side'].split(','))] for i,r in ids])
    for i,r in ids:
        y=first+(i-1)*29.45
        lost=r['concat_UFBoot']=='-' or r['in_SH50']=='0'
        if lost or i%2:fig.box(850,y-14,685,28,'#FFF0E4' if lost else '#F1F6F8')
        fig.txt(874,y+5,f'{i:02}',16,gold if lost else slate,'middle',True)
        for x,k in [(960,'pp1'),(1046,'q1')]:
            fig.txt(x,y+5,'%.3f'%float(r[k]),16,ink,'middle')
        for x,k,c in [(1104,'gCF',blue),(1270,'sCF',teal)]:
            q=float(r[k])
            fig.box(x,y-5,82,10,'#DCE6EC');fig.box(x,y-5,.82*q,10,c)
            fig.txt(x+136,y+5,f'{q:.1f}',16,ink,'end')
        for x,k in [(1441,'concat_UFBoot'),(1505,'in_SH50')]:
            t=r[k] if x==1441 else ('yes' if r[k]=='1' else '–')
            fig.txt(x,y+5,'–' if t=='-' else t,16,gold if t in ('–','-') else ink,'middle',True)
    fig.line(40,1901,1527,1901)
    fig.txt(40,1932,'Green labels mark five added genomes. Orange marks splits absent from concatenation (ML) or the collapsed-tree analysis (SH).',18,slate)
    fig.txt(40,1962,'LPP, local posterior probability. q₁, ASTRAL quartet support. gCF and sCF are percentages. ML shows ultrafast bootstrap support.',18,slate)
    fig.txt(40,1992,'The tree is oriented at Strepsirrhini for display. Branch lengths are arbitrary. SH excludes poorly resolved internal edges.',18,slate)
    fig.save(root/'figures'/'tree.svg')
cladogram()

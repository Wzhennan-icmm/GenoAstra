#!/usr/bin/env python3
"""Count quartets directly in locus trees and after suppressing weak edges."""
import csv,sys,itertools,collections
from pathlib import Path
from conflict_trees import parse,read,write,splits
from introgression import guides,expanded,exact,save,holm,fmt
root,out=map(Path,sys.argv[1:3]);out.mkdir(exist_ok=True,parents=True)
def infer(trees,tips):
    a,b,c,o=tips;three={a,b,c};universe=three|{o}
    assert universe<=trees[0],tips
    hits=set()
    for q in trees[1]:
        side=q&universe
        if len(side)==2:
            pair=side if o not in side else universe-side
            hits.add(1 if pair=={b,c} else 2 if pair=={a,c} else 0)
    assert len(hits)<=1
    return next(iter(hits),3)
def process(tag):
    d=root/tag
    rows=[r for r in read(d/'locus_stats.tsv') if r['status']=='included']
    roots=[parse(z.strip()) for z in (d/'genes_raw.nwk').open()]
    assert len(rows)==len(roots)
    for label in ('raw','sh50'):
        if label=='sh50':
            for tree in roots:tree.shrink()
        db=[(t.leaves(),[set(k.split(',')) for k in splits(t)]) for t in roots]
        extended=tag.startswith('plus')
        for j,(group,a,b,c,o) in enumerate(expanded() if extended else guides(),1):
            if (group=='Papio')!=(tag in ('papionini3','plusP')):continue
            q=('E' if extended else 'Q')+f'{j:02d}';tips=a,b,c,o
            tab=collections.defaultdict(collections.Counter)
            for r,t in zip(rows,db):
                x=infer(t,tips);tab[r['chr']][x]+=1
            total=sum(tab.values(),collections.Counter())
            u,v,w,miss=(total[i] for i in range(4))
            n=u+v+w
            delta=[z[1]-z[2] for z in tab.values()]
            rec=dict(id=q,group=group,panel=tag,trees=label,P1=a,P2=b,P3=c,O=o,used=len(rows),
                concordant=u,P2_P3=v,P1_P3=w,unresolved=miss,discordance=(v+w)/n if n else None,
                p_flip=exact(delta))
            records.append(rec)
            for k,z in tab.items():by_chr.append([q,tag,label,k,*[z[i] for i in range(4)]])
records=[];by_chr=[]
replica='--replicate' in sys.argv
for tag in ['gibbon3','papionini3']+([] if replica else ['plusN','plusP']):process(tag)
for lab in ['raw','sh50']:
    for prefix,size in [('Q',28),('E',30)]:
        if replica and prefix=='E':continue
        group=[r for r in records if r['trees']==lab and r['id'][0]==prefix]
        assert len(group)==size
        holm(group,'p_flip','holm_flip')
        print('SUMMARY',prefix,lab,len(group),sum(r['holm_flip']<.05 for r in group))
save(out,'quartets',records)
write(out/'quartet_chr.tsv','id panel trees chr concordant P2_P3 P1_P3 unresolved',by_chr)
for r in records:
    if r['id'] in ('Q02','Q15','Q18','Q28','E01','E20','E22','E27') or r['holm_flip']<.05:print('QSUB',*map(fmt,r.values()))

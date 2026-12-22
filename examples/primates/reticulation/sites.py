#!/usr/bin/env python3
"""Assembly quartet site patterns on a common, complete mask. No genotype inference."""
from pathlib import Path
import sys,math,collections,itertools
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'conflict'))
import conflict_trees as ct, introgression as ds
from design import groups,panel,outgroups,swaps
def records(x,loci,order):
    a,b,c,o=[x[t] for t in order]
    idx=np.flatnonzero((a!=b)|(a!=c))
    i,j,k,r=(v[idx] for v in (a,b,c,o))
    pur=lambda t:(t==65)|(t==71)
    pat=[(i==r)&(j==k),(j==r)&(i==k),(k==r)&(i==j)]
    tv=[pur(i)!=pur(j),pur(i)!=pur(j),pur(i)!=pur(k)]
    ends=[int(l['concat_end1']) for l in loci]
    pos=np.searchsorted(ends,idx,side='right')
    xc=np.array([np.bincount(pos[m],minlength=len(loci)) for m in pat+[p&t for p,t in zip(pat,tv)]]).T.tolist()
    return [(int(l['chr']),int(l['length']),tuple(row[:3]),tuple(row[3:])) for l,row in zip(loci,xc)]
def paired(g,mode,rl,alt):
    def agg(recs):
        d=collections.defaultdict(lambda:np.zeros(2))
        for ch,n,x,y in recs:d[ch]+=(x if mode=='all' else y)[:2]
        return np.stack([d[k] for k in sorted(d)])
    a,b=map(agg,(rl,alt))
    n=len(a);assert len(b)==n
    def diff(z):
        return (z[...,0]-z[...,1])/z.sum(axis=-1)
    def jk(x):return diff(x.sum(axis=0)-x)
    change=jk(b)-jk(a)
    se=np.sqrt((n-1)*np.var(change))
    rng=np.random.default_rng(72105)
    ii=rng.integers(0,n,(20000,n))
    dist=diff(b[ii].sum(axis=1))-diff(a[ii].sum(axis=1))
    lo,hi=np.quantile(dist,[.025,.975])
    return dict(group=g,mask=mode,old=swaps[g][0],new=swaps[g][1],chromosomes=n,
        delta_D=diff(b.sum(axis=0))-diff(a.sum(axis=0)),paired_jk_SE=se,loo_min=min(change),loo_max=max(change),
        boot_low=lo,boot_high=hi)
def run(src,dst):
    dst.mkdir(exist_ok=True,parents=True)
    main=[];extended=[];hyb=[];delta=[];block=[];rotation=[]
    for g in groups:
        p=src/g
        x={t:np.frombuffer(seq.encode(),np.uint8) for t,seq in ct.fasta(p/'alignment.fa').items()}
        loci=ct.read(p/'loci.tsv')
        assert all(len(a)==int(loci[-1]['concat_end1']) for a in x.values())
        primary={}
        for name in ['primary','switch']:
            ts=panel(g,name)[:-1]
            for triple in itertools.combinations(ts,3):
                focal=list(triple)==ts[:3]
                for o in outgroups[g] if focal else outgroups[g][:1]:
                    order=(*triple,o)
                    rec=records(x,loci,order)
                    if focal and o==outgroups[g][0]:
                        primary[name]=rec
                        assert all(ds.patterns(*(v[int(l['concat_start1'])-1:int(l['concat_end1'])].tobytes() for v in [x[t] for t in order]))==r[1:] for r,l in zip(rec[:120],loci))
                    for mode in ['all','tv']:
                        info=dict(group=g,panel=name,mask=mode,P1=triple[0],P2=triple[1],P3=triple[2],O=o)
                        blocks={}
                        entry=dict(**info,**ds.contrast(rec,mode,0,blocks))
                        if focal:
                            main.append(entry)
                            for ch,v in blocks.items():block.append(dict(**info,chr=ch,loci=v[0],bp=v[1],ABBA=v[2],BABA=v[3],BBAA=v[4]))
                        if o==outgroups[g][0]:
                            for i,(a,b,c) in enumerate([(0,1,2),(0,2,1),(1,2,0)]):
                                item=dict(**dict(info,P1=triple[a],P2=triple[b],P3=triple[c]),**ds.contrast(rec,mode,i))
                                extended.append(item)
                                if focal:rotation.append(item)
        for mode in ['all','tv']:delta.append(paired(g,mode,primary['primary'],primary['switch']))
        if g=='bab':
            for ctrl in ['DH79','COP','Panu','Pan0','Purs','Pkin','Pham','Ppap']:
                # Identity by state among sites distinguishing two exemplar assemblies.
                for y in ['Pcyn','YC2']:
                    if ctrl=='Panu':continue
                    distinct=(x[y]!=x['Panu'])
                    yellow=int(np.sum(distinct&(x[ctrl]==x[y])))
                    olive=int(np.sum(distinct&(x[ctrl]==x['Panu'])))
                    hyb.append(dict(query=ctrl,yellow=y,olive='Panu',different=int(distinct.sum()),yellow_match=yellow,
                              olive_match=olive,other=int(distinct.sum())-yellow-olive,olive_fraction_matched=olive/(olive+yellow)))
    for mode in ['all','tv']:
        ds.holm([r for r in main if r['mask']==mode],'p_flip','holm')
        ds.holm([r for r in extended if r['mask']==mode],'p_flip','holm')
    for name,rows in [('outgroups',main),('site_rotations',extended),('site_blocks',block),('controls',hyb),('paired',delta)]:ds.save(dst,name,rows)
    for r in rotation:
        print('FOCAL',*(ds.fmt(r[t]) for t in 'group panel mask P1 P2 P3 O ABBA BABA BBAA D SE_chr loo_min loo_max p_flip holm'.split()))
    for r in delta:print('PAIR',*map(ds.fmt,r.values()))
    for r in hyb:print('CONTROL',*map(ds.fmt,r.values()))
    for g in groups:
        for name in ['primary','switch']:
            for m in ['all','tv']:
                a=[r for r in main if r['group']==g and r['panel']==name and r['mask']==m]
                print('OUT',g,name,m,len(a),min(r['D'] for r in a),max(r['D'] for r in a),max(r['holm'] for r in a),sum(r['holm']<.05 for r in a),a[0]['holm'])
if __name__=='__main__':run(*map(Path,sys.argv[1:]))

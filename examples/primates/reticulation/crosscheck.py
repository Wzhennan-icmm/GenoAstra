#!/usr/bin/env python3
"""Recheck only the four focal sequences at each locus and compare related triplets."""
from pathlib import Path
import sys,itertools,collections
import numpy as np
from sites import ct,ds,records
from design import panel
sys.path.insert(0,str(Path(__file__).resolve().parent))
from quartets import test
def run(data,count,dst):
    dst.mkdir(exist_ok=True,parents=True)
    sister=[];votes=[];perchr=[]
    for g in ['bab','ape']:
        p=data/g
        x={t:np.frombuffer(seq.encode(),np.uint8) for t,seq in ct.fasta(p/'alignment.fa').items()}
        loci=ct.read(p/'loci.tsv')
        qtbl=ct.read(count/g/'by_chr.tsv')
        for v in ['primary','switch']:
            ts=panel(g,v)
            for o in [ts[-1]]:
                a,b,c=ts[:3]
                q=[a,b,c,o]
                rec=records(x,loci,q)
                for kind in ['all','tv']:
                    hist=collections.defaultdict(lambda:[0]*4)
                    for chrom,_,allc,tvc in rec:
                        z=(allc if kind=='all' else tvc)[::-1]
                        idx=z.index(max(z)) if z.count(max(z))==1 else 3
                        hist[chrom][idx]+=1
                    for ch,z in hist.items():perchr.append([g,v,kind,ch,*z])
                    votes.append(dict(group=g,panel=v,mask=kind,ordered=','.join(q),unresolved=sum(z[3] for z in hist.values()),**test([z[:3] for z in hist.values()])))
            if g=='ape':
                quartets=itertools.product([ts[0]]+(['Nleu'] if v=='primary' else []),['Ngab','Nann'],['Ncon'],[ts[-1]])
            else:
                quartets=itertools.product(['Purs'],['Pkin'],[ts[2]],['Panu','Pham','Ppap'])
            for q in quartets:
                for variant in (v,'weak' if v=='primary' else 'switchsh'):
                    mat=[]
                    for r in qtbl:
                        if r['panel']!=variant:continue
                        ts0=[r[k] for k in ['t1','t2','t3','t4']]
                        if set(ts0)!=set(q):continue
                        vals=[0]*3
                        for i in range(1,4):
                            pair={ts0[0],ts0[i]}
                            k,=[j for j in range(3) if (q[0] in pair)==(q[j+1] in pair)]
                            vals[k]=int(r['n1'+str(i+1)])
                        mat.append(vals)
                    assert len(mat)==(20 if g=='bab' else 25)
                    sister.append(dict(group=g,panel=variant,ordered=','.join(q),treatment='ML' if v==variant else 'SH',**test(mat)))
    for k in ('all','tv'):ds.holm([r for r in votes if r['mask']==k],'p_tree','holm4')
    for k in ('ML','SH'):
        fam=[r for r in sister if r['treatment']==k]
        assert len(fam)==12
        ds.holm(fam,'p_tree','holm12')
    ds.save(dst,'four_tip',votes)
    ds.save(dst,'neighborhood',sister)
    ct.write(dst/'four_tip_chromosomes.tsv','group panel mask chr n12 n13 n14 unresolved',perchr)
    for r in votes:print('VOTE',*map(ds.fmt,r.values()))
    for r in sister:print('NEIGHBOR',*map(ds.fmt,r.values()))
if __name__=='__main__':run(*map(Path,sys.argv[1:]))

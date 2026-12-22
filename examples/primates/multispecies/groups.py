#!/usr/bin/env python3
"""Expand the three disputed panels without changing the original window order."""
from pathlib import Path
import csv,sys,zipfile,re
from collections import Counter
import joint as j
base=j.base
control=base/'validation/results'
caps={'gibbon':220,'papionini':160,'platyrrhini':144}
def main():
    j.data,j.out=map(Path,sys.argv[1:3])
    j.out.mkdir(parents=True)
    j.db={};j.called=Counter();j.count=Counter();j.human=set();j.info=[];j.results=[]
    j.panel={a['code']:a for a in j.tsv(base/'panel.tsv')}
    j.registry={a['code']:a for a in j.tsv(base/'assemblies.tsv')}
    j.reps={c for c,row in j.registry.items() if c!='Hsap' and row['selected_ncbi_level'] in ('Chromosome','Complete Genome')}
    j.read_tips()
    nearest=j.old_loci()
    j.dist={k:nearest(k) for k in j.db['Hsap']}
    pool={k for k in j.human if j.count[k]>=12 and j.dist[k]>=40000}
    assert len(pool)==42534
    with zipfile.ZipFile(control/'PrimateValidation.zip') as z:
        for g,n in caps.items():
            tips=j.co.PARAMS[g][0].split()
            common=pool.intersection(*(j.db[t].keys() for t in tips))
            order=j.select(common,n*3,False)
            assert len(order)>n*2
            j.write(j.out/(g+'.order.tsv'),['rank','anchor'],enumerate(order,1))
            for factor in [1,2,3]:
                tag=g+str(factor)
                chosen=order[:n*factor]
                j.alignment(tag,tips,chosen,False)
                if factor==1:
                    for file in ('alignment.fa','loci.phy'):
                        assert (j.out/tag/file).read_bytes()==z.read('PrimateValidation/data/'+g+'/'+file)
                for k in range(1,5):
                    source=control/('data' if k<=2 else 'extra')/g/('A01_'+str((k-1)%2+1))/'bpp.ctl'
                    ctl=source.read_text()
                    for cmd,v in [('burnin',j.co.PARAMS[g][4]),('nsample',20000),('nloci',len(chosen))]:
                        ctl,num=re.subn('(?m)^'+cmd+r' = \d+$',cmd+' = '+str(v),ctl)
                        assert num==1
                    folder=j.out/tag/('A01_'+str(k))
                    folder.mkdir()
                    (folder/'bpp.ctl').write_text(ctl)
                print('GROUP',tag,len(chosen),len(common),flush=True)
    j.write(j.out/'summary.tsv','panel tips loci chromosomes sites variable informative min_pair_bp min_callable_loci nearest_old_start_bp min_chained_species'.split(),j.results)
if __name__=='__main__':main()

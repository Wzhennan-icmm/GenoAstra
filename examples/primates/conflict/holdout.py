#!/usr/bin/env python3
"""Select disjoint windows for replication."""
from pathlib import Path
import csv,sys,zipfile,re
from collections import Counter
from collections import defaultdict
import bisect
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'multispecies'))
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
    positions=defaultdict(list)
    for d in (base/'results',base/'validation/results/data',base/'multispecies/results/data'):
        for f in sorted(d.rglob('loci.tsv')):
            for r in j.tsv(f):
                c,s=j.coord(r['anchor']);positions[c].append(s)
    for c,v in positions.items():positions[c]=sorted(set(v))
    assert len(positions)==22
    print('VERIFY prior unique positions',sum(map(len,positions.values())))
    def nearest(k):
        c,s=j.coord(k);a=positions[c];i=bisect.bisect_left(a,s)
        return min(abs(s-p) for p in a[max(0,i-1):i+1])
    j.dist={k:nearest(k) for k in j.db['Hsap']}
    pool={k for k in j.human if j.count[k]>=12 and j.dist[k]>=70000}
    for g in ['gibbon','papionini']:
        tips=j.co.PARAMS[g][0].split()
        common=pool.intersection(*(j.db[t].keys() for t in tips))
        order=[];last=defaultdict(lambda:-1000000)
        for k in sorted(common,key=j.coord):
            c,s=j.coord(k)
            if s-last[c]>=140000:
                last[c]=s;order.append(k)
        assert len(order)>5000
        j.alignment(g+'3',tips,order,False)
    j.write(j.out/'summary.tsv','panel tips loci chromosomes sites variable informative min_pair_bp min_callable_loci nearest_old_start_bp min_chained_species'.split(),j.results)
if __name__=='__main__':main()

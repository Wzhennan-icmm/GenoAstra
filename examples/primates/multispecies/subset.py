#!/usr/bin/env python3
"""A post hoc location and orientation sensitivity analysis within the 216-locus sample."""
from pathlib import Path
import sys,collections
import joint as j
j.data,data,report=map(Path,sys.argv[1:4])
j.out=data
j.db={};j.called=collections.Counter();j.count=collections.Counter();j.human=set();j.info=[];j.results=[]
j.panel={a['code']:a for a in j.tsv(j.base/'panel.tsv')}
j.registry={a['code']:a for a in j.tsv(j.base/'assemblies.tsv')}
j.reps={c for c,row in j.registry.items() if c!='Hsap' and row['selected_ncbi_level'] in ('Chromosome','Complete Genome')}
j.read_tips()
j.dist={r['anchor']:int(r['nearest_old_start_bp']) for r in j.tsv(data/'joint216/loci.tsv')}
subset=[r['anchor'] for r in j.tsv(report/'spatial_loci.tsv') if r['panel']=='joint216' and int(r['consistent_including_Hsap'])==12]
assert len(subset)==len(set(subset))==151 and set(subset)<j.dist.keys()
j.alignment('joint151',list(j.panel),subset,True)
for i in (1,2):
    d=data/'joint151'/('A01_'+str(i))
    d.mkdir()
    ctl=(data/'joint216'/d.name/'bpp.ctl').read_text()
    assert 'nloci = 216' in ctl and 'threads = 3' in ctl
    (d/'bpp.ctl').write_text(ctl.replace('nloci = 216','nloci = 151'))
j.write(data/'strict_summary.tsv','panel tips loci chromosomes sites variable informative min_pair_bp min_callable_loci nearest_old_start_bp min_chained_species'.split(),j.results)

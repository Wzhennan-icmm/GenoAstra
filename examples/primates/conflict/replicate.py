#!/usr/bin/env python3
"""Re-evaluate the two clade-specific inferences in the held-out regions."""
from pathlib import Path
import sys
from conflict_trees import read,write
root=Path(sys.argv[1])
rows=[];summary=[]
for group in ('gibbon3','papionini3'):
    old=root/'trees'/group
    check=root/'replicate'/group
    a,b=[read(p/'locus_stats.tsv') for p in [old,check]]
    assert not {r['anchor'] for r in a}&{r['anchor'] for r in b}
    assert len(b)==(10404 if group=='gibbon3' else 9830)
    print('RETEST',*(check/'rf.tsv').read_text().splitlines()[1].split())
    for label in ['astral','concat']:
        d,e=[{r['side']:r for r in read(p/'concordance.tsv') if r['reference']==label} for p in [old,check]]
        print('REPRODUCE',group,label,len(d),len(set(d)&set(e)),len(set(d)^set(e)))
        summary.append([group,label,len(a),len(b),len(d),len(set(d)&set(e)),len(set(d)^set(e))])
        for k in sorted(set(d)|set(e)):
            z=[group,label,k]
            for q in [d,e]:
                z.extend([q[k][field] if k in q else '-' for field in ['concat_UFBoot','pp1','q1','gCF','sCF','in_SH50']])
            rows.append(z)
            if label=='astral' or (k not in d or k not in e):print('BRANCH',*z)
write(root/'tables/replication.tsv','panel inference discovery_loci test_loci available shared RF',summary)
cols=['concat_UFBoot','pp1','q1','gCF','sCF','in_SH50']
write(root/'tables/replication_splits.tsv',['panel','inference','side']+['initial_'+k for k in cols]+['test_'+k for k in cols],rows)
q=read(root/'flow/replicate_gene/quartets.tsv')
d=read(root/'flow/replication/primary.tsv')
links=[]
for r in d:
    k=r['id'];z=[k,*[r[f] for f in ['P1','P2','P3','O','D','holm_flip','holm_any_guide']]]
    for label in ['raw','sh50']:
        s,=[row for row in q if row['id']==k and row['trees']==label]
        assert [s[f] for f in ['P1','P2','P3','O']]==z[1:5]
        z+=[s[f] for f in ['concordant','P2_P3','P1_P3','unresolved','discordance','holm_flip']]
    links.append(z)
    if min(float(z[i]) for i in (6,13,19))<.05:print('JOINT',*z)
write(root/'tables/concordant_tests.tsv','id P1 P2 P3 O D Holm_D Holm_all raw_12 raw_23 raw_13 raw_unresolved raw_discordance raw_Holm SH_12 SH_23 SH_13 SH_unresolved SH_discordance SH_Holm',links)

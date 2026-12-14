#!/usr/bin/env python3
"""Build the aggregate synteny and coverage tables from the individual pair outputs."""
import json,sys,csv
from pathlib import Path
from bench.prepare import meta,sha
import gzip
def tab(name,header,rows):
    with (out/name).open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(header)
        w.writerows(rows)
out=Path("tables")
out.mkdir(exist_ok=True)
ids=list(meta)
pairs=[(ids[0],x) for x in ids[1:]]+list(zip(ids[1:],ids[2:]))
rows=[]
summary=[]
blocks=[]
sizes={}
for i,(a,b) in enumerate(pairs):
    tag=a+'__'+b
    root=Path('runs',tag)
    stats=json.loads((root/'stats.json').read_text())
    ha=100*stats['aligned_a']/stats['len_a']
    hb=100*stats['aligned_b']/stats['len_b']
    rows.append([*stats.values(), f'{ha:.4f}',f'{hb:.4f}','reference_and_adjacent' if not i else 'reference' if a==ids[0] else 'adjacent'])
    if a==ids[0]:summary.append((b,f'{ha:.4f}',stats['identity_pct']))
    for g in json.loads((root/'mumsyn.json').read_text())['genomes']:
        sizes[g['name']]=dict(g['seqs'])
    with (root/'pairs'/(tag+'.blocks.tsv')).open() as f:
        next(f)
        blocks.extend([[a,b]+r.rstrip().split('\t') for r in f])
tab('chromosomes.tsv',['assembly','chromosome','length'],((a,c,sizes[a][str(c)]) for a in ids for c in range(1,13)))
tab('summary.tsv',['assembly','ref_coverage_pct','identity_pct'],summary)
tab('pairs.tsv',[*stats.keys(),'coverage_a_pct','coverage_b_pct','comparison_type'],rows)
tab('blocks.tsv',['assembly_a','assembly_b','seq_a','start_a','end_a','seq_b','start_b','end_b','strand','alignments','aligned_bp','identity_pct'],blocks)
tab('assemblies.tsv',['assembly','species','assembly_name','nuclear_12_bp','all_records_bp','all_records','archive_sha256','nuclear_12_sha256','source'],
    ((a,d['species'].replace('_',' ').capitalize(),'GCA_009805545.1_ASM980554v1' if a=='Olon' else '.'.join(d['url'].split('/')[-1].split('.')[1:-4]),
      sum(sizes[a].values()),sum(len(s.strip()) for s in gzip.open('ref/'+a+'.fa.gz','rb') if not s.startswith(b'>')),d['nseq'],d['sha256'],sha(Path('nuclear',a+'.fa')),d['url']) for a,d in meta.items()))
(out/'tree.nwk').write_text(Path('result/strict/tree.nwk').read_text())

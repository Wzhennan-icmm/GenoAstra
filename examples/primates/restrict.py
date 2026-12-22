#!/usr/bin/env python3
"""Use only reference keys passing the version-specific human self test."""
import sys,csv
from pathlib import Path
sys.path.insert(0,'scripts')
import mumsyn as ga
wd=Path("collected")
def read(f):return list(csv.DictReader(open(f),delimiter='\t'))
keys=set(x["key"] for x in read(wd/"Hsap.anchors.tsv"))
for path in sorted(wd.glob('*.anchors.tsv')):
    code=path.name.split('.')[0]
    rows=read(path)
    keep=[r for r in rows if r['key'] in keys]
    if len(keep)==len(rows):continue
    print("Restrict",code,len(rows),len(keep))
    p=wd/(code+'.fa')
    seqs=[(n,s) for n,s in ga.read_fasta_str(p) if n in keys]
    assert len(seqs)==len(keep)
    ga.write_fasta(p,seqs)
    with path.open('w') as fh:
        w=csv.DictWriter(fh,fieldnames=rows[0].keys(),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerows(keep)
    hits=[]
    for a in keep:
        hits.append(ga.Aln(a['r'],a['q'],int(a['rs']),int(a['re']),int(a['qs']),int(a['qe']),a['strand'],float(a['identity_pct'])))
    names={id(a):r['key'] for a,r in zip(hits,keep)}
    blocks=ga.build_blocks(hits,600000,200000,3)
    fields='r rs re q qs qe strand n aligned idy'.split()
    with (wd/(code+'.blocks.tsv')).open('w') as fh:
        fh.write('\t'.join(fields+['keys'])+'\n')
        for b in blocks:
            fh.write('\t'.join([str(b[k]) for k in fields]+[','.join(sorted(names[id(a)] for a in b['_alns']))])+'\n')
    qc=wd/(code+'.qc')
    qc.write_text('\t'.join(qc.read_text().split()[:5]+list(map(str,[len(keep),len(blocks),sum(b['n'] for b in blocks),sum(b['strand']=='-' for b in blocks)])))+'\n')

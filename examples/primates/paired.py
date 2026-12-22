#!/usr/bin/env python3
"""Refit two 55-tip trees with matched coordinates and identical missing-data masks."""
from pathlib import Path
import csv,sys,argparse
from concurrent.futures import ThreadPoolExecutor
import fit
import numpy as np
sys.path.insert(0,str(Path("scripts").resolve()))
import mumsyn as ga
fit.ga=ga
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("out", type=Path)
p.add_argument("--nj-only",action="store_true")
p.add_argument("--timeout",type=int,default=1500)
args=p.parse_args()
args.out.mkdir(parents=True,exist_ok=False)
base=Path(__file__).parent
def table(n):
    return {r['code']: r for r in csv.DictReader(open(base/n),delimiter='\t')}
panel,archive=table("panel.tsv"),table("archive.tsv")
meta={t:a['species'] for t,a in panel.items()}
shared={};dbs=[{},{}]
def load(root,code):
    path=Path(root)/('collected' if root=='processed' and code=='Hsap' else '')/(code+'.fa')
    return fit.projected(path,900)
for t in meta:
    x=load("processed",t)
    y=x if panel[t]['accession']==archive[t]['accession'] else load("replacement",t)
    if t=='Hsap': human=set(x)&set(y)
    shared[t]=set(x)&set(y)&human
    dbs[0][t],dbs[1][t]=x,y
keys=sorted(human,key=fit.coord)
present=np.array([[k in shared[t] for k in keys] for t in meta],dtype=bool)
chosen=fit.choose(keys,present,96)
out=[{},{}];audit=[]
for t in meta:
    a={};b={};n=m=0
    for k in chosen:
        if k not in shared[t]:continue
        x,y=[np.frombuffer(db[t][k],dtype=np.uint8).copy() for db in dbs]
        mask=(x==45)|(y==45)
        x[mask]=y[mask]=45
        n+=int((~mask).sum())
        m+=int(np.sum(x!=y))
        a[k],b[k]=x.tobytes(),y.tobytes()
    out[0][t]=a;out[1][t]=b
    assert a and (panel[t]['accession']!=archive[t]['accession'] or m==0)
    audit.append([t,len(a),n,m])
fit.write(args.out/'differences.tsv','code matched_loci callable_before_column_filter discordant_bases'.split(),audit)
del dbs
guide=ga.parse_newick((base/'reference.nwk').read_text().strip())
args.clade_loci=96;args.max_loci=96;args.length=900;args.reps=200
def analyze(i):
    import copy
    opts=copy.copy(args)
    name=['current','archive'][i]
    opts.out=args.out/name
    opts.out.mkdir()
    result=fit.analyze("all",list(meta),opts,out[i],meta,chosen,guide)
    assert result['status']=='complete'
    result['panel']=name
    return result
with ThreadPoolExecutor(max_workers=2) as pool:
    rows=list(pool.map(analyze,[0,1]))
a,b=[args.out/name/'all' for name in ['current','archive']]
assert (a/'loci.tsv').read_bytes()==(b/'loci.tsv').read_bytes()
seqs=[dict(ga.read_fasta_str(d/'alignment.fa')) for d in [a,b]]
assert seqs[0].keys()==seqs[1].keys() and len(seqs[0])==55
for name,x in seqs[0].items():
    y=seqs[1][name]
    assert len(x)==len(y) and all((s=='-')==(t=='-') for s,t in zip(x,y))
for method in ['tree','nj']:
    x,y=[ga.tree_splits((d/(method+'.nwk')).read_text().strip())[0] for d in (a,b)]
    for row in rows:row[method+'_paired_RF']=len(x^y)
header=fit.SUMMARY+['tree_paired_RF','nj_paired_RF']
fit.write(args.out/'summary.tsv',header,[[row.get(k,'NA') for k in header] for row in rows])
print((args.out/'summary.tsv').read_text(),flush=True)

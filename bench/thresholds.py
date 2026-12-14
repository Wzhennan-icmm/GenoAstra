"""Replay archived full-assembly BLAST HSPs at six cutoffs for fixed rice windows."""
from pathlib import Path
import gzip, csv, collections, json, sys
sys.path.insert(0,str(Path("scripts").resolve()))
import genoastra_orthology as o
def rows(path):
    with open(path) as f: return list(csv.DictReader(f, delimiter='\t'))
regions={}
for r in rows('run/phylo/loci.tsv'):
    regions[r['locus'],r['species']]=o.Region(r['sequence'],int(r['start']),int(r['end']),r['strand'])
searches=rows("screen/searches.tsv")
assert len(searches)==3100
meta={r['target'] for r in searches}
assert len(meta)==11
hits=collections.defaultdict(list)
for target in sorted(meta):
    with gzip.open('screen/'+target+'.hsps.tsv.gz','rt') as f:
        for h in csv.DictReader(f,delimiter='\t'):
            a,b,x,y=map(int,(h['qstart'],h['qend'],h['sstart'],h['send']))
            if a>b:a,b,x,y=b,a,y,x
            if x>y:x,y=-x,-y
            ident=float(h['identity'])
            if 5*(b-a+1)>=int(h['qlen']) and ident>=70:
                hits[h['locus'],h['source'],target].append((h['sequence'],o.HSP(a,b,x,y,ident,float(h['bits']))))
table=[]
for cutoff in [70,75,80,85,90,95]:
    counts=collections.defaultdict(collections.Counter)
    for r in searches:
        lid,source,target=r['locus'],r['source'],r['target']
        call=o.assess(hits[lid,source,target],int(r['qlen']),regions[lid,target],coverage=80,identity=cutoff)
        assert call['expected']==int(r['expected'])
        c=counts[lid]
        c['missing']+=not call['expected']
        c['other']+=bool(call['other_qbp'])
    states={k:('competing' if v['other'] else 'unsupported' if v['missing'] else 'supported') for k,v in counts.items()}
    assert len(states)==100
    print('CUTOFF',cutoff,json.dumps(dict(collections.Counter(states.values()))))
    table.extend(dict(identity=cutoff,locus=k,missing=counts[k]['missing'],other=counts[k]['other'],status=states[k]) for k in sorted(states))
o.write_table(Path('sensitivity.tsv'),table)

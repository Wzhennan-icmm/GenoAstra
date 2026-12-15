"""Unconstrained 17-tip ML refits with single-locus and chromosome mapping controls."""
from phy17 import *
import re
folder=Path("input/phy17")
out=Path('sensitivity')
out.mkdir()
raw=dict(m.read_fasta_str(folder/'17/concat.aln.fa'))
assert set(raw)==set(ALL)
parts={k:(int(a)-1,int(b)) for k,a,b in re.findall(r'charset\s+(\w+)\s*=\s*(\d+)\s*-\s*(\d+)',(folder/'partitions.nex').read_text())}
assert len(raw[REF])==sum(b-a for a,b in parts.values())
coords={k:{} for k in parts}
for r in read_table(folder/'pool/loci.tsv'):
    if r['locus'] in parts:coords[r['locus']][r['species']]=r['sequence']
assert all(set(v)==set(ALL) for v in coords.values())
focal=ALL[:10]
def same(k,names):return len(set(coords[k][s] for s in names))==1
high='locus_0125'
controls={'drop_0125':[k for k in parts if k!=high],
          'same_focal':[k for k in parts if same(k,focal)],
          'same_all':[k for k in parts if same(k,ALL)]}
exe=shutil.which('iqtree2') or shutil.which('iqtree')
def one(tag):
    boot=tag in controls
    keep=controls[tag] if boot else [k for k in parts if k!=tag]
    recs=[(s,''.join(raw[s][parts[k][0]:parts[k][1]] for k in keep)) for s in ALL]
    if boot:
        ret=fit(out/tag,recs,keep,exe,True)
    else:
        with tempfile.TemporaryDirectory() as temp:ret=fit(Path(temp)/'fit',recs,keep,exe,False)
    return dict(test=tag,**ret)
def controls_tsv():
    rows=[dict(locus=k,ref_chr=v[REF],mismatch=','.join(n for n in ALL if v[n]!=v[REF]) or '.',**{tag:int(k in val)for tag,val in controls.items()}) for k,v in coords.items()]
    table(out/'mask.tsv',rows)
controls_tsv()
with cf.ThreadPoolExecutor(4) as pool:
    boot=list(pool.map(one,controls))
    table(out/'controls.tsv',boot)
    loo=list(pool.map(one,parts))
    table(out/'omit_locus.tsv',loo)
print('LOO_RESULTS',dict(Counter(r['topology'] for r in loo)))

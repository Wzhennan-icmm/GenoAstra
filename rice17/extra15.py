"""Add the AA-only extension to the matched-column leave-one-chromosome fits."""
from phy17 import *
import re
root=Path("input/phy17")
out=Path("extra")
out.mkdir(exist_ok=False)
names=[k for k in ALL if k not in DISTANT]
q=dict(m.read_fasta_str(root/"17"/"concat.aln.fa"))
assert set(q)==set(ALL)
parts=[(k,int(a)-1,int(b)) for k,a,b in re.findall(r"charset\s+(\w+)\s*=\s*(\d+)\s*-\s*(\d+)",(root/"partitions.nex").read_text())]
assert len(q[REF])==sum(b-a for k,a,b in parts)
coords={r['locus']:r['chrom'] for r in read_table(root/"membership.tsv")}
chroms=sorted({coords[k] for k,a,b in parts},key=int)
exe=shutil.which('iqtree2') or shutil.which('iqtree')
def go(skip):
    keep=[(k,a,b) for k,a,b in parts if coords[k]!=skip]
    recs=[(t,''.join(q[t][a:b] for k,a,b in keep)) for t in names]
    if skip is None:return fit(out/'15',recs,keep,exe,True)
    with tempfile.TemporaryDirectory() as tmp:return dict(omit_chr=skip,**fit(Path(tmp)/'fit',recs,keep,exe,False))
with cf.ThreadPoolExecutor(4) as pool:scores=list(pool.map(go,[None]+chroms))
table(out/'drop_15.tsv',scores[1:])
print('EXTRA_LOO',dict(Counter(r['topology'] for r in scores[1:])))

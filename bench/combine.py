"""Join the original GenoAstra pair records without remapping any coordinates."""
from prepare import meta,sha
from pathlib import Path
import json,shutil
out=Path("run")
(out/'pairs').mkdir(parents=True,exist_ok=False)
species=list(meta)
genomes={}
pairs=[]
for b in species[1:]:
    tag='Osat__'+b
    base=Path("runs",tag)
    state=json.loads((base/"mumsyn.json").read_text())
    stats=json.loads((base/"stats.json").read_text())
    assert not state.get('failed_pairs') and not state.get('alignment_pending')
    assert state["pairs"]==[['Osat',b]] and state["method"]=='minimap2'
    pairs.extend(state['pairs'])
    for g in state['genomes']:
        a=g['name']
        f=Path("nuclear",a+'.fa').resolve()
        assert sha(f)==g['file']['sha256']
        g['path']=str(f)
        if g.get('aln_path'):g['aln_path']=str(f)
        if a in genomes:assert genomes[a]['seqs']==g['seqs']
        genomes[a]=g
    fd=base/"pairs"/(tag+".filter.delta")
    assert stats['delta_sha256']==sha(fd)
    shutil.copyfile(fd,out/"pairs"/fd.name)
state['genomes']=[genomes[s] for s in species]
state['pairs']=pairs
(out/'mumsyn.json').write_text(json.dumps(state,indent=2)+'\n')
print("Verified all reference and query checksums for",len(pairs),"full-length chromosome comparisons.")

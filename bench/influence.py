"""Refit all subsets of the three flank-sensitive loci on the original fixed MAFFT alignment."""
from pathlib import Path
import sys, os, json, csv, itertools, re, concurrent.futures, subprocess, shutil
sys.path.insert(0,str(Path("scripts").resolve()))
import mumsyn as m
d=Path('run/phylo')
orig=Path('prior/run/phylo')
with (d/'orthology/decisions.tsv').open() as f:r=list(csv.DictReader(f,delimiter='\t'))
base=[x['locus'] for x in r if int(x['kept'])]
weak=[x['locus'] for x in r if x['reason']=='weak_flanks']
assert len(base)==31 and len(weak)==3
data=dict(m.read_fasta_str(str(orig/'concat.aln.fa')))
parts={l:(int(i)-1,int(j)) for l,i,j in re.findall(r'charset (\w+) = (\d+)-(\d+);',(orig/'partitions.nex').read_text())}
assert len(parts)==100
def select(selected):
    return [(k,''.join(v[i:j] for l,(i,j) in parts.items() if l in selected).upper()) for k,v in data.items()]
current=dict((n,v.upper()) for n,v in m.read_fasta_str(str(d/'concat.aln.fa')))
assert dict(select(base))==current
print('ALIGNMENT_IDENTICAL',len(base),len(next(iter(current.values()))),weak)
strict=m.tree_splits((orig/'species_tree.treefile').read_text())[0]
flanked=m.tree_splits(json.loads((d/'tree.json').read_text())['newick'])[0]
def fit(case):
    idx,what,names=case
    dest=Path('subsets',str(idx))
    dest.mkdir(parents=True,exist_ok=False)
    keep=set(base)-set(names) if what=='drop' else set(base)|set(names)
    recs=select(keep)
    m.write_fasta(str(dest/'aln.fa'),recs)
    cmd=[shutil.which('iqtree2') or 'iqtree','-s','aln.fa','--prefix','tree','-T','1','-m','GTR+G','--seed','37']
    if what=='add':cmd+=['-B','1000']
    subprocess.run(cmd,cwd=dest,stdout=subprocess.DEVNULL,check=True)
    nw=(dest/'tree.treefile').read_text().strip()
    sp,tips=m.tree_splits(nw)
    assert set(data)==tips
    rf1,rf2=len(sp^strict),len(sp^flanked)
    summary=[what,','.join(names) or '-',len(keep),len(recs[0][1]),rf1,rf2,nw]
    print('SUBSET',*summary[:6],flush=True)
    return summary
tasks=[('add',v) for size in range(4) for v in itertools.combinations(weak,size)]
tasks.extend(('drop',[l]) for l in base)
with concurrent.futures.ThreadPoolExecutor(4) as pool:
    rows=list(pool.map(fit,[(i,q,v) for i,(q,v) in enumerate(tasks)]))
with open('influence.tsv','w') as f:
    w=csv.writer(f,delimiter='\t',lineterminator='\n')
    w.writerow(['test','changed_loci','retained','sites','rf_to_strict','rf_to_flanked','newick'])
    w.writerows(rows)

"""Sensitivity to removing auto exclusions from the previous nested 173-locus matrix."""
from pathlib import Path
import csv, hashlib, json, re, shutil, subprocess, sys
sys.path.insert(0, 'scripts')
import mumsyn as m

d=Path('prior/flanked')
method=sys.argv[1]
with open('audit/independent/decisions.tsv') as f:
    calls={r['locus']:r for r in csv.DictReader(f,delimiter='\t')}
def digest(path):
    return hashlib.sha256(path.read_bytes().replace(b'\r\n',b'\n')).hexdigest()
print("Input file", digest(d/'concat.aln.fa'))
def normalized(data):
    return hashlib.sha256(repr(sorted((n,v.upper()) for n,v in data)).encode()).hexdigest()
assert normalized(m.read_fasta_str(str(d/'concat.aln.fa')))=='3e5c1abc4e06b8fa4be3c4fc26a80906cd18f463b4cc13b39e7369049f79eb5e'
assert digest(d/'partitions.nex')=='24d1217261c8c2ad5ae42a974dca2254f46efa2a73fc67f046551615d099711b'
parts=[(lid,int(a)-1,int(b)) for lid,a,b in re.findall(r'charset\s+(locus_\d+)\s*=\s*(\d+)-(\d+);',(d/'partitions.nex').read_text())]
assert len(parts)==173 and len({k for k,a,b in parts})==173 and parts[0][1]==0 and all(i[2]==j[1] for i,j in zip(parts,parts[1:]))
seq=m.read_fasta_str(str(d/'concat.aln.fa'))
assert len(seq)==11 and all(len(s)==parts[-1][2] for sp,s in seq)
drop=[k for k,a,b in parts if calls[k]['kept']=='0' and method=='auto']
included=[(k,a,b) for k,a,b in parts if k not in drop]
out=Path('sensitivity')
out.mkdir(exist_ok=True)
dest=out/method
fasta=str(dest)+'.fa'
m.write_fasta(fasta,[(name,''.join(s[a:b] for k,a,b in included)) for name,s in seq])
al=m.alignment_stats(m.read_fasta_str(fasta))
assert al['length']==sum(b-a for k,a,b in included)
iq=shutil.which('iqtree2') or shutil.which('iqtree')
cmd=[iq,'-s',fasta,'--prefix',str(dest),'-T','4','-m','GTR+G','-o','Lper','--seed','37','-B','1000']
print('FIT',method,len(included),drop,al,cmd,flush=True)
with open(str(dest)+'.stdout','w') as log:
    subprocess.run(cmd,stdout=log,check=True)
tree=Path(str(dest)+'.treefile').read_text().strip()
prior=Path('previous.nwk').read_text().strip()
a,taxa=m.tree_splits(prior)
b,taxa2=m.tree_splits(tree)
assert taxa==taxa2==set(dict(seq)) and len(a)==len(b)==8
result=dict(panel=method,n=len(included),dropped=drop,alignment=al,cmd=cmd,iqtree=Path(str(dest)+'.iqtree').read_text().splitlines()[0],unrooted_rf_vs_prior=len(a^b),shared_splits=len(a&b),tree=tree,sha256=digest(Path(fasta)))
print('SENSITIVITY',json.dumps(result))
Path(str(dest)+'.json').write_text(json.dumps(result,indent=2))

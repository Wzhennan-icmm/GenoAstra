#!/usr/bin/env python3
"""Known topology. Four ingroup sequences and a more distant outgroup, with one reverse strand."""
import subprocess, random, json
from collections import Counter
from pathlib import Path

rng=random.Random(4421)
def change(s,p):
    return ''.join(rng.choice('ACGT'.replace(c,'')) if rng.random()<p else c for c in s)
def rc(s):
    return s.translate(str.maketrans('ACGT','TGCA'))[::-1]

root=''.join(rng.choices('ACGT',k=90000))
ab,cd=change(root,.023),change(root,.015)
s={'A':change(ab,.006),'B':change(ab,.006),'C':change(cd,.007),'D':change(cd,.006),'E':change(root,.045)}
for name,seq in s.items():
    Path(name+'.fa').write_text('>chr1\n'+(rc(seq) if name=='D' else seq)+'\n')
args=['--strict-loci','--locus-min-gap','50','--loci','20','--locus-len','500','--seed','42','--tree-ref','C','--outgroup','E','--iqtree-model','GTR+G','--formats','svg','-t','2']
inp=[name+'='+name+'.fa' for name in s]
def run(argv):
    print('CMD', ' '.join(argv),flush=True)
    subprocess.run(argv,check=True)
def read(f):
    return {v.splitlines()[0]:''.join(v.splitlines()[1:]) for v in f.read_text().split('>')[1:]}
def stats(mode):
    p=Path(mode)/'phylo'
    x=json.loads((p/'tree.json').read_text())
    strings=read(p/'concat.aln.fa')
    vv=pp=0
    for col in zip(*strings.values()):
        data=Counter(v for v in ''.join(col).upper() if v in 'ACGT')
        vv+=len(data)>1
        pp+=sum(n>=2 for n in data.values())>=2
    print('REPORT',mode,x['alignment'],'RECALCULATED',vv,pp,'TREE',x['newick'],'CALL',x['iqtree_cmd'],flush=True)
    assert x['strict_loci'] and x['locus_min_gap']==50
    assert (x['alignment']['variable'],x['alignment']['parsimony_informative'])==(vv,pp)
    assert x['alignment']['complete']==10000
    assert (vv,pp)==(1011,392)
    import csv
    rows=list(csv.DictReader((p/'loci.tsv').open(),delimiter='\t'))
    assert len(rows)==100
    for r in rows:
        ref=next(i for i in rows if i['locus']==r['locus'] and i['species']=='C')
        a,b=int(ref['start'])-1,int(ref['end'])
        name=r['species']
        assert read(p/'loci'/(r['locus']+'.fa'))[name]==s[name][a:b]
        assert r['strand']==('-' if name=='D' else '+')
    print('Verified all 100 raw sequences and strands',mode,flush=True)
run(['nucmer','--multi','-p','bylocus','--aligner','minimap2','--preset','asm20','--pairs','all','--bootstrap','1000','--tree-msa','locus']+args+inp)
stats('bylocus')
run(['genoastra','run','-o','bysuper','--aligner','minimap2','--preset','asm20','--pairs','all','--bootstrap','0','--tree-msa','concat']+args+inp)
stats('bysuper')
assert Path('bylocus/phylo/loci.tsv').read_bytes()==Path('bysuper/phylo/loci.tsv').read_bytes()
print('Identical sampled coordinates for the two interfaces and MSA modes',flush=True)
import shutil
Path('both').mkdir()
shutil.copytree('bylocus/pairs','both/pairs')
shutil.copy2('bylocus/mumsyn.json','both/mumsyn.json')
run(['genoastra','tree','-o','both','--tree-methods','bpp','--bpp-mode','A01,A00','--bpp-runs','2','--bpp-burnin','1000','--bpp-sampfreq','2','--bpp-nsample','3000']+args)
b=json.loads(Path('both/phylo/tree.json').read_text())['methods']['bpp']
assert len(b['A00']['params'])==8
print('Verified 8 A00 columns and 2 chains', b['A00']['min_ess'])
print('BPP',b['guide_tree'],b['A01'],flush=True)
assert b['A01']['map_tree']=='(((A,B),(C,D)),E);' and b['A01']['runs_agree']
assert Path('bylocus/phylo/loci.tsv').read_bytes()==Path('both/phylo/loci.tsv').read_bytes()

before=Path("both/phylo/tree.json").read_bytes()
for flags in [['--tree-msa','concat','--tree-partition'],['--tree-ref','unknown']]:
    failed=subprocess.run(['genoastra','tree','-o','both']+args+flags)
    assert failed.returncode and Path("both/phylo/tree.json").read_bytes()==before
print('Failed reruns did not overwrite prior results')

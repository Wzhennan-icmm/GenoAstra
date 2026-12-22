#!/usr/bin/env python3
"""Audit both species-tree methods against the published Data S4."""
from pathlib import Path
import sys,csv,hashlib,subprocess,json
from collections import Counter
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base),str(Path('scripts').resolve())]
import mumsyn as ga,fit
fit.ga=ga
URL='https://raw.githubusercontent.com/ecgenomics/agingprimates/1c33fa8f2fa39bbcd62aa14963df23c108271d7f/inputs/science.abn7829_data_s4.nex.tree'
DIGEST='423e1447806a5c66f48aaf56a1ed7e391dc1557353578e0e92a97ec39a2fca70'
# Accession matches in NCBI BioProject 1031930. Taxon pruning is a sensitivity
# check, not independent sampling. No name substitution or taxonomic remapping.
project=set('Hagi Hmue Hklo Ncon Ngab Ctor Pkin Purs Ccal Alan Cmaj'.split())
meta={r['code']:r for r in csv.DictReader(open(base/'panel.tsv'),delimiter='\t')}
def read(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,header,rows):
    fit.write(dest/(p+'.tsv'),header.split(),rows)
def drop(tree,taxa):
    result=fit.prune(ga.parse_newick(tree),taxa)+';'
    s,t=ga.tree_splits(result)
    assert set(t)==set(taxa)
    return s
def key(s,tips):
    return ','.join(min([sorted(s),sorted(tips-s)],key=lambda x:(len(x),x)))
def code_tree(tree):
    import re
    names={d['species']:code for code,d in meta.items()}
    return re.sub(r'(?<=[(,])([A-Za-z_]+)(?=[:,)])',lambda m:names.get(m[1],m[1]),tree)

data,dest=map(Path,sys.argv[1:3])
dest.mkdir(parents=True,exist_ok=True)
s4=subprocess.check_output(['curl','--fail','-sSL','--retry','4',URL])
assert hashlib.sha256(s4).hexdigest()==DIGEST
base55=set(meta)
meta.update({r['code']:r for r in read(Path(__file__).parent/'additional.tsv')})
s4=code_tree(s4.decode().strip())
taxa=set(meta)
shared=taxa&ga.tree_splits(s4)[1]
assert len(shared&base55)==42 and len(shared-project&base55)==31
results=[]
for panel in ['all','joint216','sixty']:
    for method in ['astral','concat','astral_sh50']:
        tree=(data/panel/(method+'.nwk')).read_text().strip()
        current=ga.tree_splits(tree)[1]
        for label,subset in [('exact',shared),('legacy42',shared & base55),('legacy31',(shared-project)&base55)]:
            tips=subset&current
            a=drop(tree,tips);b=drop(s4,tips)
            assert len(a)==len(b)==len(tips)-3
            fmt=lambda s:'|'.join(sorted(key(set(x),tips) for x in s)) or '-'
            row=[panel,method,label,len(tips),len(a),len(a&b),len(a^b),fmt(a-b),fmt(b-a),','.join(sorted(tips))]
            results.append(row)
            print('BENCH',*row[:-1])
write('benchmark','panel inference subset taxa available shared RF only_estimate only_Data_S4 codes',results)

#!/usr/bin/env python3
"""Compare ML and individual A01 modes on identical common tips."""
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
s4=code_tree(s4.decode().strip())
taxa=set(meta)
shared=taxa&ga.tree_splits(s4)[1]
assert len(shared)==42 and len(shared-project)==31
refs={'first256':code_tree((base/'results/current/all/tree.nwk').read_text().strip()),
      'fresh384':code_tree((base/'validation/results/data/all/tree.nwk').read_text().strip()),
      'Kuderna_S4':s4,'Kuderna_pruned':s4}
results=[];detail=[];changes=[]
for x in (72,144,216,151):
    tag='joint'+str(x)
    d=data/tag
    estimates={'ML':code_tree((d/'tree.nwk').read_text().strip())}
    for i in (1,2):estimates['BPP'+str(i)]=(d/('A01_'+str(i))/'mode.nwk').read_text().strip()
    for name,tree in estimates.items():
        assert ga.tree_splits(tree)[1]==taxa
        for label,ref in refs.items():
            tips=shared if label=='Kuderna_S4' else shared-project if label=='Kuderna_pruned' else taxa
            a=drop(tree,tips);b=drop(ref,tips)
            assert len(a)==len(b)==len(tips)-3
            row=[tag,name,label,len(tips),len(a),len(a&b),len(a^b)]
            results.append(row)
            if name=='ML':print('VERIFY',*row)
            for which,sides in [('estimate',a-b),('reference',b-a)]:
                for part in sorted(key(s,tips) for s in sides):
                    detail.append([tag,name,label,which,part])
    a,b=map(lambda t:ga.tree_splits(estimates[t])[0],('BPP1','BPP2'))
    both=a&b
    ml,_,support=fit.split_info(estimates['ML'])
    assert len(support)==52
    for side in sorted(a|b|ml,key=lambda s:key(s,taxa)):
        changes.append([tag,key(side,taxa),int(side in a),int(side in b),support.get(side,'-')])
write('reference','panel estimator reference taxa splits shared RF',results)
write('differences','panel estimator reference only_in smaller_side',detail)
write('splits55','panel smaller_side BPP1_mode BPP2_mode ML_UFBoot',changes)

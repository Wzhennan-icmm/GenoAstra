#!/usr/bin/env python3
"""Audit unrooted splits on exact binomials; keep taxon pruning explicit."""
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
def compare(a,b,common):
    s=drop(trees[a],common);t=drop(trees[b],common)
    row=[a,b,len(common),len(s),len(t),len(s&t),len(s^t),round(len(s^t)/(len(s)+len(t)),6)]
    for k in sorted(s^t,key=lambda x:key(x,common)):
        diffs.append([a,b,len(common),a if k in s else b,key(k,common)])
    return row
def match(group,longer=False):
    ml=data/group
    msc=data.parent/'extra'/group if longer else ml
    label=group+('_relaxed' if group=='backbone' else '_long') if longer else group
    tree=code_tree((ml/'tree.nwk').read_text().strip())
    split,tips,uf=fit.split_info(tree)
    m=json.loads((msc/'summary.json').read_text())
    probs=[];pair=[]
    for j in ('1','2'):
        samples=read(msc/('topologies_'+j+'.tsv'))
        assert sum(int(r['n']) for r in samples)==m['requested_draws']
        pr=Counter()
        for r in samples:
            sp,ts=ga.tree_splits(r['rooted_newick'])
            assert ts==tips
            for s in sp:pr[s]+=int(r['n'])
        probs.append({s:k/m['requested_draws'] for s,k in pr.items()})
        pair.append(len(split^ga.tree_splits(m['MAP'+j])[0]))
    for side in sorted(split|set(probs[0])|set(probs[1]),key=lambda s:key(s,tips)):
        p,q=[x.get(side,0) for x in probs]
        if side in split or max(p,q)>=.01:
            supports.append([label,key(side,tips),uf.get(side,'-'),round(p,6),round(q,6),round(abs(p-q),6)])
    old=drop(trees['first256'],tips)
    return [label,len(tips),m['loci'],m['bp'],m['requested_draws'],len(split^old),*pair,m['unrooted_RF'],round(m['MAP1_freq'],5),round(m['MAP2_freq'],5),round(m['max_PP_difference'],5)]
data,dest=map(Path,sys.argv[1:3]);dest.mkdir(parents=True,exist_ok=True)
r=base/'results'
s4=subprocess.check_output(['curl','--fail','-sSL','--retry','4',URL])
assert hashlib.sha256(s4).hexdigest()==DIGEST
trees={'Kuderna_S4':code_tree(s4.decode().strip())}
for name,path in [('historical',base/'reference.nwk'),('first256',r/'current/all/tree.nwk'),('archive256',r/'archive/all/tree.nwk'),('paired96',r/'matched/current/all/tree.nwk'),('paired96_archive',r/'matched/archive/all/tree.nwk'),('fresh384',data/'all/tree.nwk'),('joint72',data/'joint/tree.nwk')]:
    trees[name]=code_tree(path.read_text().strip())
preview='--ml-only' in sys.argv
for i in ([] if preview else ['1','2']):
    trees['A01_'+i]=(data/'joint'/('A01_'+i)/'map.nwk').read_text().strip()
taxa=set(meta)
for label,tree in trees.items():
    s,t=ga.tree_splits(tree)
    if label=='Kuderna_S4':assert len(t)==236
    else:assert t==taxa and len(s)==52,(label,t^taxa)
shared=taxa&ga.tree_splits(trees['Kuderna_S4'])[1]
assert len(shared)==42 and project<=shared
write('taxa','code species accession exact_S4 project_1031930',[[k,v['species'],v['accession'],int(k in shared),int(k in project)] for k,v in meta.items()])
results=[];diffs=[];supports=[]
for label in list(trees)[1:]:
    for tips in (shared,shared-project):
        results.append(compare(label,'Kuderna_S4',tips))
    if label!='first256':results.append(compare(label,'first256',taxa))
    if label not in ('historical','first256','archive256','fresh384'):
        results.append(compare(label,'fresh384',taxa))
assert results[0][5:7]==[34,10]
write('topology','tree reference taxa splits_a splits_b shared RF normalized_RF',results)
write('discordance','tree reference taxa only_in smaller_side',diffs)
write('methods','panel tips loci sites samples_per_chain RF_ML_first256 RF_ML_A01_1 RF_ML_A01_2 RF_between_A01 MAP1_freq MAP2_freq max_clade_PP_delta',[
    match(g) for g in (() if preview else ('joint','backbone','gibbon','papionini','platyrrhini','strepsirrhini'))]+([] if preview else [match(g,True) for g in ('gibbon','papionini','platyrrhini','backbone')]))
write('support','panel smaller_side ML_UFBoot_pct unrooted_PP1 unrooted_PP2 abs_delta',supports)
if not preview:
    checks=[]
    for group in ('gibbon','papionini','platyrrhini','backbone'):
        batches=[{r['clade']:(float(r['PP1']),float(r['PP2'])) for r in read(path/'clades.tsv')}
                 for path in (data/group,data.parent/'extra'/group)]
        for clade in sorted(batches[0].keys() | batches[1].keys()):
            freqs=[val for batch in batches for val in batch.get(clade,(0.,0.))]
            if max(freqs)>=.01:
                checks.append([group,clade,*freqs,round(max(freqs)-min(freqs),6)])
    write('across_runs','group rooted_clade initial_1 initial_2 sensitivity_1 sensitivity_2 range',checks)
    for group in ('gibbon','papionini','platyrrhini','backbone'):
        print('RANGE',*max([r for r in checks if r[0]==group],key=lambda r:r[-1]))
new,t,u=fit.split_info(trees['fresh384'])
prev=read(r/'split_support.tsv')
lookup={x['smaller_side']:x for x in prev}
actual={key(s,t):u[s] for s in new}
columns=['historical','current','archive','matched_current','matched_archive']
write('splits55','smaller_side historical first256 archive256 paired96 paired96_archive fresh384',[[k,*[lookup.get(k,{}).get(col,'0' if col=='historical' else '-') for col in columns],actual.get(k,'-')] for k in sorted(actual.keys()|lookup.keys(),key=lambda x:(x.count(','),x))])
for f in ['topology','methods','splits55']:print((dest/(f+'.tsv')).read_text())
order={r['species'] for r in read(base/'panel.tsv') if r['code'] in 'Hsap Ptro Pabe Nleu Mmul Panu Rrox Sbol Cjac Pcup Lcat Mmur'.split()}
codes={k for k in meta if meta[k]['species'] in order}
assert len(codes)==12
print('PASS comparison',len(actual),len(shared),'atlas RF',len(drop(trees['fresh384'],codes)^drop(trees['first256'],codes)))

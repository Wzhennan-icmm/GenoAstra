#!/usr/bin/env python3
"""Unpooled diagnostics for matched A01 runs and unconstrained ML trees."""
import csv,sys,itertools,shutil,zipfile,re,json,gzip
from collections import Counter
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base),str(Path('scripts').resolve())]
import mumsyn as ga,fit
fit.ga=ga
earlier=base/'validation/results'
def read(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,headers,rows):
    fit.write(dest/(p+'.tsv'),headers.split(),rows)
def code_tree(tree):
    return re.sub(r'(?<=[(,])([A-Za-z_]+)(?=[:,)])',lambda m:species.get(m[1],m[1]),tree)
def key(side):
    return ','.join(sorted(side))
def canonical(x):
    return ga.canon_rooted(ga.parse_newick(re.sub(r'\s*#[0-9.eE+-]+','',x)))+';'
def bits(x,t):
    return x if min(t) not in x else t-x
def rounded(x):return round(float(x),7)
def split_rhat(halves,n):
    # For binary presence indicators, the variance of a half-chain
    # follows directly from its frequency. This is ordinary split R-hat.
    x=np.asarray(halves)
    assert np.all((x>=0)&(x<=1)) and n>1
    W=np.mean(x*(1-x))*n/(n-1)
    B_over_n=np.var(x,ddof=1)
    if W==0:return float("inf") if B_over_n>0 else None
    return float(np.sqrt((n-1)/n+B_over_n/W))
def chain(folder,n,draws,g):
    wd=folder/('A01_'+str(n))
    ctl=(wd/'bpp.ctl').read_text().splitlines()
    start=next(s.strip() for s in ctl if s.strip().startswith('('))
    assert canonical(start).endswith(';')
    seed=next(int(l.split('=')[1]) for l in ctl if l.startswith('seed'))
    assert 'nsample = '+str(draws) in ctl
    if (wd/'out.mcmc.txt').exists():
        lines=[canonical(s) for s in open(wd/'out.mcmc.txt') if s.strip()]
        summary=ga.parse_bpp_a01(str(wd/'out.txt'))
        assert sum(z[0] for z in summary['trees'])==len(lines)
        assert len(lines)==draws+1 and lines[0]==canonical(start)
        lines=lines[1:]
    elif (wd/'draws.nwk.gz').exists():
        with gzip.open(wd/'draws.nwk.gz','rt') as f:lines=f.read().splitlines()
    elif (wd/'draws.nwk').exists():
        lines=(wd/'draws.nwk').read_text().splitlines()
    else:
        assert n<=2 and (g=='joint72' or (not g.startswith('joint') and g.endswith('1')))
        prev='joint' if g=='joint72' else g[:-1]
        with zipfile.ZipFile(earlier/'PrimateValidation.zip') as z:
            lines=z.read('PrimateValidation/data/'+prev+'/'+wd.name+'/draws.nwk').decode().splitlines()
    assert len(lines)==draws and all(x.endswith(';') for x in lines)
    if not (wd/'draws.nwk.gz').exists():
        (wd/'draws.nwk.gz').write_bytes(gzip.compress(('\n'.join(lines)+'\n').encode(),mtime=0))
    return lines,seed

targets={
'gibbon':[
 ('Nomascus_first','Hagi Hklo Hleu Hmol Hmue Hpil Ssyn'),
 ('Hylobates_first','Hleu Ncon Ngab Nleu Nsik Ssyn'),
 ('Hoolock_Symphalangus','Hleu Ssyn'),
 ('Nomascus_Symphalangus','Ncon Ngab Nleu Nsik Ssyn'),
 ('Nomascus_concolor','Ncon Nleu Nsik'),
 ('Nomascus_gabriellae','Ngab Nleu Nsik')],
'papionini':[
 ('northern_pair','Panu Pham'),
 ('southern_three','Pcyn Pkin Purs'),
 ('cynocephalus_ursinus','Pcyn Purs'),
 ('kindae_ursinus','Pkin Purs')],
'platyrrhini':[
 ('Aotus_callitrichines','Anan Cjac Lros Soed'),
 ('Aotus_cebines','Anan Cimi Sbol'),
 ('alternative_cebines_callitrichines','Cimi Cjac Lros Sbol Soed')]
}
targets['joint']=sum(targets.values(),[])
def series(tag,meta):
    group=re.sub(r'\d+$','',tag)
    d=data/tag
    count=2 if group=='joint' else 4
    draws=5000 if count==2 else 20000
    tips=frozenset(r['code'] for r in read(d/'taxa.tsv'))
    assert len(tips)==int(meta['tips'])
    loc={r['anchor'] for r in read(d/'loci.tsv')}
    assert len(loc)==int(meta['loci'])
    if tag=='joint151':
        assert loc<panel_loci[group] and len(panel_loci[group])==216
    else:
        if group in panel_loci:assert panel_loci[group]<loc
        panel_loci[group]=loc
    if tag=='joint72' or (group!='joint' and tag.endswith('1')):
        src=earlier/'data'/('joint' if tag=='joint72' else group)
        for name in ('tree.nwk','ml.json'):
            if not (d/name).exists():shutil.copyfile(src/name,d/name)
    ml=(d/'tree.nwk').read_text().strip()
    sp,t,sup=fit.split_info(code_tree(ml))
    assert t==tips and len(sp)==len(t)-3
    if group not in initial_ml:initial_ml[group]=sp
    base_rf=len(sp^initial_ml[group])
    full_rf=len(sp^main384) if group=='joint' else 'NA'
    allchains=[];modes=[];seeds=[];freqs=[]
    for n in range(1,count+1):
        x,seed=chain(d,n,draws,tag)
        allchains.append(x);seeds.append(seed)
        f=Counter(x)
        best,nmax=f.most_common(1)[0]
        freqs.append(f)
        modes.append(best)
        (d/('A01_'+str(n))/'mode.nwk').write_text(best+'\n')
        modes_out.append([tag,n,seed,draws,len(f),nmax,rounded(nmax/draws),sum(v==nmax for v in f.values()),sum(x[i]!=x[i+1] for i in range(draws-1)),len(ga.tree_splits(best)[0]^sp),best])
    assert len(set(seeds))==count
    unique=set().union(*freqs)
    topology={}
    for tree in unique:
        s,t=ga.tree_splits(tree)
        assert t==tips and len(s)==len(t)-3
        topology[tree]=ga.rooted_clades(ga.parse_newick(tree))
    rf=[];tv=[]
    for i,j in itertools.combinations(range(count),2):
        delta=sum(abs(freqs[i][u]-freqs[j][u]) for u in unique)/(2*draws)
        rooted=len(topology[modes[i]]^topology[modes[j]])
        dist=len(ga.tree_splits(modes[i])[0]^ga.tree_splits(modes[j])[0])
        rf.append(dist);tv.append(delta)
        comparisons.append([tag,i+1,j+1,rooted,dist,rounded(delta)])
    special={frozenset(z.split()):k for k,z in targets[group]}
    clades=set.union(*topology.values())|set(special)
    values=[]
    for side in sorted(clades,key=lambda x:(len(x),key(x))):
        # Posterior frequencies refer to a rooted clade. ML support refers to
        # the corresponding unrooted split, independent of the display node.
        present={tree for tree,sides in topology.items() if side in sides}
        pp=[sum(f[u] for u in present)/draws for f in freqs]
        hi=max(pp);lo=min(pp)
        if hi<.01 and side not in special:continue
        other=special.get(side,'-')
        uf=sup.get(bits(side,tips),'-')
        shifts=[];halves=[]
        for i,records in enumerate(allchains,1):
            flag=np.fromiter((u in present for u in records),dtype=bool,count=draws)
            left=flag[:draws//2].mean();right=flag[draws//2:].mean()
            changes=np.flatnonzero(flag[1:]!=flag[:-1])+1
            longest=int(np.diff(np.r_[0,changes,draws]).max())
            shifts.append(abs(left-right));halves.extend([left,right])
            details.append([tag,key(side),other,i,rounded(pp[i-1]),rounded(left),rounded(right),rounded(abs(left-right)),len(changes),longest])
        rhat=split_rhat(halves,draws//2)
        if hi>=.05:values.append((rounded(hi-lo),rounded(max(shifts)),key(side),rhat))
        row=[tag,meta['loci'],other,key(side),uf,*pp,*(['NA']*(4-count)),rounded(hi-lo),rounded(max(shifts)),rounded(rhat) if rhat is not None else 'NA']
        clade_rows.append(row)
        if side in special:focal.append(row)
    top=max(values)
    swing=max(r[1] for r in values)
    summary=[tag,len(tips),meta['loci'],meta['sites'],count,draws,base_rf,full_rf,max(rf),rounded(max(tv)),top[0],swing,top[2],max([rounded(v[3]) for v in values if v[3] is not None],default='NA')]
    summaries.append(summary)
    print('SUMMARY',*summary,flush=True)
if __name__=='__main__':
    data,dest=map(Path,sys.argv[1:3]);dest.mkdir(exist_ok=True,parents=True)
    species={r['species']:r['code'] for r in read(base/'panel.tsv')}
    main384=ga.tree_splits(code_tree((earlier/'data/all/tree.nwk').read_text().strip()))[0]
    initial_ml={};panel_loci={}
    modes_out=[];comparisons=[];summaries=[];details=[];clade_rows=[];focal=[]
    for panel in ('summary.tsv','strict_summary.tsv','group_summary.tsv'):
        if not (data/panel).exists():continue
        for r in read(data/panel):
            series(r['panel'],r)
    write('summary','panel species loci sites chains draws_per_chain RF_ML_smallest RF_ML_384 max_RF_modes max_TV max_clade_range max_half_shift most_discordant_clade max_split_Rhat',summaries)
    write('modes','panel chain seed draws unique_trees mode_count mode_frequency mode_ties switches RF_ML_mode rooted_mode',modes_out)
    write('pairs','panel chain1 chain2 rooted_RF unrooted_RF topology_TV',comparisons)
    header='panel loci label rooted_clade ML_UFBoot PP1 PP2 PP3 PP4 range max_half_shift split_Rhat'
    write('focal',header,focal);write('clades',header,clade_rows)
    write('mixing','panel rooted_clade label chain PP first_half second_half abs_shift switches longest_run',details)
    print('PASS panels',len(summaries),'chains',len(modes_out))

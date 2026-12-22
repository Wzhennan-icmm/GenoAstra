#!/usr/bin/env python3
"""Diagnose individual topology chains. Never combine probabilities from different data."""
from pathlib import Path
from collections import Counter
from functools import lru_cache
import sys,gzip,itertools,re,csv,shutil,math,warnings
import numpy as np
import arviz as az
sys.path.insert(0,str(Path('scripts').resolve()))
import mumsyn as ga
def write(p,header,rows):
    with p.open('w') as out:
        writer=csv.writer(out,delimiter='\t',lineterminator='\n')
        writer.writerow(header.split() if isinstance(header,str) else header)
        writer.writerows(rows)
def num(x):
    return 'NA' if x is None or math.isnan(x) else round(float(x),7)
def quality(x,binary=False):
    if np.ptp(x)==0:return None,None,None
    if all(np.ptp(u)==0 for u in x):return float('inf'),0.,0.
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        rh=az.rhat(x,method='split' if binary else 'rank')
        ess=az.ess(x,method='bulk')
        tail=None if binary else az.ess(x,method='tail')
    return rh,ess,tail
@lru_cache(maxsize=50000)
def canonical(t):return ga.canon_rooted(ga.parse_newick(t))+';'
def clean(line):return canonical(re.sub(r'\s*[#:]\s*[0-9.eE+-]+','',line.strip()))
def splitkey(x):return ','.join(sorted(x))
def read_chain(a):
    ctl=(a/'bpp.ctl').read_text().splitlines()
    get=lambda key:next(line.split('=',1)[1].strip() for line in ctl if line.startswith(key+' ='))
    start=clean(next(line.strip() for line in ctl if line.strip().startswith('(')))
    draws=int(get('nsample'))
    file=a/'trees.nwk.gz'
    if file.exists():
        with gzip.open(file,'rt') as f:rows=[l.strip() for l in f]
    else:
        with (a/'out.mcmc.txt').open() as f:rows=[clean(line) for line in f if line.strip()]
        assert len(rows)==draws+1 and rows[0]==start,(a,len(rows),start,rows[0])
        assert sum(x[0] for x in ga.parse_bpp_a01(str(a/'out.txt'))['trees'])==draws+1
        rows=rows[1:]
        file.write_bytes(gzip.compress(('\n'.join(rows)+'\n').encode(),mtime=0))
    assert len(rows)==draws
    return rows,start,int(get('seed')),int(get('nloci')),get('speciestree').split()[1]
def report(tag,dirs,dest,store):
    nchain=len(dirs)
    rows=[];modes=[];freq=[];seeds=[];starts=[];changes=[];counts=set()
    for a in dirs:
        y,start,seed,nloci,p=read_chain(a)
        rows.append(y);freq.append(Counter(y));seeds.append(seed);starts.append(start)
        best,n=freq[-1].most_common(1)[0];modes.append(best)
        sw=sum(i!=j for i,j in zip(y,y[1:]));changes.append(sw)
        counts.add(len(y))
        store['chains'].append([tag,a.name,seed,nloci,p,len(y),len(freq[-1]),sw,n,num(n/len(y)),sum(v==n for v in freq[-1].values()),start,best])
    assert len(counts)==1 and len(set(seeds))==nchain
    if not tag.startswith('full'):assert len(set(starts))==(3 if len(ga.tree_splits(starts[0])[1])==3 else nchain)
    draws=len(rows[0]);trees=sorted(set.union(*(set(f) for f in freq)))
    ix={t:i for i,t in enumerate(trees)}
    indices=np.array([[ix[z] for z in r] for r in rows],dtype=np.int32)
    clades=[];splits=[];leafsets=set()
    for tree in trees:
        n=ga.parse_newick(tree)
        c=ga.rooted_clades(n);clades.append(c)
        s,tips=ga.tree_splits(tree);splits.append(s)
        leafsets.add(frozenset(tips))
        assert len(c)==len(tips)-2
    assert len(leafsets)==1
    rf=[];rooted=[];tv=[]
    for i,j in itertools.combinations(range(nchain),2):
        a,b=ix[modes[i]],ix[modes[j]]
        rf.append(len(splits[a]^splits[b]))
        rooted.append(len(clades[a]^clades[b]))
        tv.append(sum(abs(freq[i][t]-freq[j][t]) for t in trees)/(2*draws))
        store['pairs'].append([tag,dirs[i].name,dirs[j].name,rooted[-1],rf[-1],num(tv[-1])])
    gaps=[];shifts=[];rhats=[];effs=[];undetected=0
    for c in sorted(set.union(*clades),key=lambda c:(len(c),splitkey(c))):
        v=np.array([c in u for u in clades],dtype=np.int8)[indices]
        prop=np.mean(v,axis=1)
        hi=prop.max();lo=prop.min()
        if hi<.01:continue
        halves=v.reshape((nchain,2,draws//2)).mean(axis=-1)
        diff=np.abs(halves[:,0]-halves[:,1]);sw=np.count_nonzero(v[:,1:]!=v[:,:-1],axis=1)
        variable=hi>=.05 and lo<=.95
        r,e,_=quality(v.astype(float),True) if variable else (None,None,None)
        key=splitkey(c)
        if hi>=.05:
            gaps.append((hi-lo,key));shifts.append(max(diff))
        if variable:
            rhats.append(r);effs.append(e)
            if min(sw)==0:undetected+=1
        store['clades'].append([tag,key,*[num(p) for p in prop],*(['NA']*(4-nchain)),num(hi-lo),num(max(diff)),int(variable),num(r),num(e),min(sw),max(sw)])
        for k,z in enumerate(v):
            borders=np.r_[0,np.flatnonzero(z[1:]!=z[:-1])+1,draws]
            store['halves'].append([tag,key,dirs[k].name,num(halves[k,0]),num(halves[k,1]),sw[k],np.diff(borders).max()])
    gap,which=max(gaps)
    high=max(rhats,default=None);low=min(effs,default=None)
    if not rhats:status='concentrated' if max(rooted)==0 and gap<=.05 and max(shifts)<=.05 else 'discordant'
    elif max(rooted)==0 and gap<=.05 and max(shifts)<=.05 and high<1.01 and low>=400 and undetected==0:status='passes_screen'
    else:status='discordant'
    if max(changes)==0:status='invariant' if max(rooted)==0 else 'discordant'
    z=[tag,len(tips),nloci,nchain,draws,len(set(starts)),min(changes),max(changes),max(rf),max(rooted),num(max(tv)),num(gap),num(max(shifts)),len(effs),num(high),num(low),undetected,status,which if gap else '-']
    print('PANEL',*z,flush=True)
    store['summary'].append(z)
    return modes
def main():
    source,dest=map(Path,sys.argv[1:3]);dest.mkdir(parents=True,exist_ok=True)
    headers={'summary':'panel tips loci chains draws starts min_switches max_switches max_mode_RF max_rooted_mode_RF max_TV max_gap max_half variables max_Rhat min_bulk_ESS variables_with_static_chain status largest_gap_clade',
             'chains':'panel chain seed loci pSNL draws unique switches mode_count mode_frequency ties start mode',
             'clades':'panel clade C1 C2 C3 C4 gap half_shift variable split_Rhat bulk_ESS min_switches max_switches',
             'halves':'panel clade chain first_half second_half switches longest_run',
             'pairs':'panel chain1 chain2 rooted_mode_RF mode_RF TV'}
    store={k:[] for k in headers};modes={}
    for panel in sorted(p for p in source.iterdir() if p.is_dir() and (p/'C1').is_dir()):
        dirs=[panel/('C'+str(i)) for i in range(1,5)]
        modes[panel.name]=report(panel.name,dirs,dest,store)
        if panel.name=='full216':
            for j,label in enumerate(['original_move','low_SNL']):
                report('full216_'+label,dirs[j*2:j*2+2],dest,store)
    assert modes
    for k,h in headers.items():write(dest/(k+'.tsv'),h,store[k])
    replication=[]
    for k in sorted(modes):
        if not k.endswith('_A'):continue
        b=k[:-1]+'B'
        def keys(tag):return {r['anchor'] for r in csv.DictReader((source/tag/'selection.tsv').open(),delimiter='\t')}
        x,y=keys(k),keys(b);assert len(x)==len(y)==88 and not x&y
        r=[];u=[]
        for m,n in itertools.product(modes[k],modes[b]):
            r.append(len(ga.rooted_clades(ga.parse_newick(m))^ga.rooted_clades(ga.parse_newick(n))))
            u.append(len(ga.tree_splits(m)[0]^ga.tree_splits(n)[0]))
        replication.append([k[:-2],len(x&y),min(r),max(r),min(u),max(u),r.count(0),u.count(0)])
    write(dest/'panels.tsv','taxa overlap min_rooted_RF max_rooted_RF min_RF max_RF matched_rooted_of_16 matched_unrooted_of_16',replication)
    print('PASS panels',len(modes),'chains',len(modes)*4)
if __name__=='__main__':main()

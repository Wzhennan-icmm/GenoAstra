#!/usr/bin/env python3
"""BPP topology checks and scalar diagnostics. Report interval evidence conditional on each history."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys,collections,itertools,csv,gzip,math,hashlib,shutil
import numpy as np
from bpp import design,models
from monitor import quality,report,write,num,clean,az,ga
def parse(p):
    with gzip.open(p/'out.mcmc.txt.gz','rt') as fh:
        h=fh.readline().strip().split()
        values=np.loadtxt(fh)
    assert len(h)==values.shape[1] and np.isfinite(values).all()
    assert len(set(values[:,0]))==len(values)
    return h,values
def diagnose(task):
    tag,root,dst=task;src=root/tag
    g,ts=design[tag.rsplit('_',1)[0]];a,b,c=ts.split()
    base=dst/'inputs'/tag;base.mkdir(parents=True,exist_ok=True)
    for name in ['selection.tsv','loci.phy','imap.txt']:shutil.copyfile(src/name,base/name)
    o=collections.defaultdict(list)
    dirs=[src/('C'+str(k)) for k in range(1,5)]
    for p in dirs:
        (p/'out.mcmc.txt').write_bytes(gzip.decompress((p/'out.mcmc.txt.gz').read_bytes()))
    report(tag,dirs,base,o)
    for p in dirs:shutil.copyfile(p/'trees.nwk.gz',base/(p.name+'.trees.nwk.gz'))
    for mod in models:
        folders=[src/(('C' if mod=='A01' else mod)+str(i)) for i in range(1,5)]
        for wd in folders:
            ctl=(wd/'bpp.ctl').read_text()
            seed=int(ctl.splitlines()[0].split()[-1])
            ndraw=int(next(l.split()[-1] for l in ctl.splitlines() if l.startswith('nsample')))
            packed=(wd/'out.mcmc.txt.gz').read_bytes()
            o['manifest'].append([tag,mod,wd.name,seed,ndraw,hashlib.sha256(gzip.decompress(packed)).hexdigest()])
            (base/(wd.name+'.ctl')).write_text(ctl)
        if mod=='A01':continue
        data=[parse(p) for p in folders]
        headers=data[0][0]
        assert all(h==headers for h,x in data)
        matrix=np.stack([x for h,x in data])
        assert matrix.shape[:2]==(4,ndraw)
        col={k:matrix[:,:,i] for i,k in enumerate(headers) if i}
        if mod=='MSC':
            age=col['tau:4:R']-col['tau:5:S']
            assert age.min()>=0
            col['discordance']=2/3*np.exp(-2*age/col['theta:5:S'])
            key='discordance'
        else:key,=[k for k in col if k.startswith('phi:') and k.endswith(':H<-T')]
        ok=True;peak=0.;low=float('inf');lt=low
        for k,x in col.items():
            rh,eff,tail=quality(x)
            passed=rh is not None and rh<1.01 and eff>=400 and tail>=400
            ok=ok and passed
            peak=max(peak,rh or float('inf'));low=min(low,eff or 0);lt=min(lt,tail or 0)
            o['parameters'].append([tag,mod,k,ndraw,*map(num,x.mean(axis=1)),num(rh),num(eff),num(tail),int(passed),
                                    *[num(v) for u in x for v in np.quantile(u,[.025,.5,.975])]])
        x=col[key]
        direction={'MSC':'none','forward':c+'->'+b,'prior':c+'->'+b,'reverse':b+'->'+c}[mod]
        quant=list(map(num,np.quantile(x,[.025,.5,.975]))) if ok else ['NA']*3
        o['fits'].append([tag,mod,ts.replace(' ',','),direction,ndraw,key,num(peak),num(low),num(lt),int(ok),*map(num,x.mean(axis=1)),*quant])
        if mod!='MSC':
            prior_b=4 if mod=='prior' else 1
            for eps in [.01,.05]:
                z=(x<=eps).astype(float)
                p0=1-(1-eps)**prior_b
                p=z.mean()
                r,e,_=quality(z,binary=True)
                # Posterior odds of phi>epsilon over phi<=epsilon, divided by prior odds.
                # Avoid infinite estimates and unstable tail extrapolation.
                adequate=bool(ok and r is not None and r<1.01 and e>=400 and min(p,1-p)*e>=20 and
                              min(z.sum(axis=1))>=5 and max(z.sum(axis=1))<=ndraw-5)
                bf=(1-p)/p*p0/(1-p0) if adequate else None
                o['intervals'].append([tag,mod,direction,prior_b,eps,num(p0),*map(int,z.sum(axis=1)),num(p),num(r),num(e),int(ok),int(adequate),num(bf),num(1/math.sqrt(e*p*(1-p))) if adequate else "NA"])
        # Retain every 100th target draw for visual inspection only. All tests above use unthinned chains.
        with gzip.open(base/(mod+'.target.tsv.gz'),'wt') as f:
            print('draw\tC1\tC2\tC3\tC4',file=f)
            for i in range(99,x.shape[1],100):print(i+1,*x[:,i],sep='\t',file=f)
    return o
def main(src,dst):
    dst.mkdir(exist_ok=True,parents=True)
    headers={'summary':'panel tips loci chains draws starts min_switches max_switches max_mode_RF max_rooted_mode_RF max_TV max_gap max_half variables max_Rhat min_bulk_ESS variables_with_static_chain status largest_gap_clade',
             'chains':'panel chain seed loci pSNL draws unique switches mode_count mode_frequency ties start mode',
             'clades':'panel clade C1 C2 C3 C4 gap half_shift variable split_Rhat bulk_ESS min_switches max_switches',
             'halves':'panel clade chain first_half second_half switches longest_run',
             'pairs':'panel chain1 chain2 rooted_mode_RF mode_RF TV',
             'parameters':'panel model parameter draws mean1 mean2 mean3 mean4 Rhat bulkESS tailESS passed '+' '.join(f'q{v}_{i}' for i in range(1,5) for v in ['025','50','975']),
             'fits':'panel model taxa direction draws target max_Rhat min_bulk min_tail passed mean1 mean2 mean3 mean4 lower median upper',
             'intervals':'panel model direction beta_b eps prior_le hits1 hits2 hits3 hits4 posterior_le indicator_Rhat indicator_ESS scalars_pass adequate BF_gt_vs_le logBF_MCSE',
             'manifest':'panel model chain seed draws trace_sha256'}
    out={k:[] for k in headers}
    tags=[g+'_'+p for g in design for p in ['A','B'] if (src/(g+'_'+p)).exists()]
    with ProcessPoolExecutor(3) as pool:
        for rep in pool.map(diagnose,[(t,src,dst) for t in tags]):
            for k in headers:out[k]+=rep[k]
    for k,v in headers.items():write(dst/('bpp_'+k+'.tsv'),v,out[k])
    for g in design:
        if g+'_A' not in tags or g+'_B' not in tags:continue
        a,b=[set(row.split()[0] for row in (src/(g+'_'+p)/'selection.tsv').read_text().splitlines()[1:]) for p in ['A','B']]
        assert len(a)==len(b)==100 and not a&b
    for t in tags:
        a=[r for r in out['chains'] if r[0]==t]
        print('TOPO',t,*(r[-1] for r in a),*[r[9] for r in a])
    for v in out['fits']:
        print('SCALAR',*v[:5],*v[6:10],*v[-3:])
    for v in out['intervals']:
        if v[-3]:print('EVIDENCE',v[0],v[1],v[4],v[-2],v[-1])
    print('SUMMARY',len(tags),len(out['manifest']),sum(r[9] for r in out['fits']),len(out['fits']),sum(r[-3] for r in out['intervals']))
if __name__=='__main__':main(*map(Path,sys.argv[1:3]))

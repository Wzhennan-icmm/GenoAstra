#!/usr/bin/env python3
"""Scalar diagnostics and MSC-only expected gene genealogy discordance."""
from pathlib import Path
import csv,gzip,sys
import numpy as np
from monitor import write,num,quality
from network import trios,followup
src,dest=map(Path,sys.argv[1:3]);dest.mkdir(exist_ok=True,parents=True)
extra='--extra' in sys.argv
post='--followup' in sys.argv
long_run='--long' in sys.argv or extra or post
nc=4 if long_run else 2
stats=[];focus=[]
for tag,(_,taxa,_) in (followup if post else trios).items():
    for model in ('MSC','forward','reverse','prior'):
        if extra and (tag,model) not in [('genera','reverse'),('south','forward'),('south','reverse'),('southAlt','reverse')]:continue
        if long_run and not post and model=='MSC' and tag!='southAlt':continue
        tables=[]
        for i in range(1,nc+1):
            p=src/tag/(model+str(i))/'out.mcmc.txt.gz'
            with gzip.open(p,'rt') as f:
                h=f.readline().split();x=np.loadtxt(f)
            assert x.shape==((200000 if extra else 80000 if long_run else 20000),len(h)),(tag,model,h,x.shape)
            assert len(set(x[:,0]))==len(x)
            assert np.all(np.isfinite(x))
            if i==1:headers=h
            else:assert headers==h
            tables.append(x)
        vals=np.array(tables)
        col={k:vals[:,:,i] for i,k in enumerate(headers) if i}
        if model=='MSC':
            age=col['tau:4:R']-col['tau:5:S']
            assert np.all(age>=0) and np.all(col['theta:5:S']>0)
            col['MSC_coalescent_units']=2*age/col['theta:5:S']
            col['MSC_discordance']=2/3*np.exp(-col['MSC_coalescent_units'])
            target='MSC_discordance'
        else:
            target,=[k for k in col if k.startswith('phi:') and k.endswith(':H<-T')]
        qp=[]
        for k,x in col.items():
            rh,eff,tail=quality(x)
            ok=rh is not None and rh<1.01 and eff>=400 and tail>=400
            qp.append(ok)
            rec=[tag,model,k,*[num(z) for z in x.mean(axis=1)],num(rh),num(eff),num(tail),int(ok)]
            # Chain-specific intervals for all parameters, even when the diagnostic fails.
            for y in x:rec.extend([num(z) for z in np.quantile(y,[.025,.5,.975])])
            stats.append(rec)
            if k==target:res=rec
        a,b,c=taxa.split()
        direction={'MSC':'none','forward':c+'->'+b,'reverse':b+'->'+c,'prior':c+'->'+b}[model]
        rec=[tag,model,taxa.replace(' ',','),direction,*res[2:],int(all(qp))]
        print('NET',*rec,flush=True)
        focus.append(rec)
header='parameter '+' '.join('mean_'+str(i+1) for i in range(nc))+' rank_Rhat bulk_ESS tail_ESS pass_parameter '+' '.join(f'q{p}_{i+1}' for i in range(nc) for p in ('025','50','975'))
write(dest/'parameters.tsv','trio model '+header,stats)
write(dest/'network.tsv','trio model species direction '+header+' pass_all',focus)
print('PASS conditional fits',len(focus))

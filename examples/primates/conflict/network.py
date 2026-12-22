#!/usr/bin/env python3
"""Fit a three-taxon MSC null and conditional MSci alternatives in BPP A00.
No edge direction or existence is inferred from a nonzero posterior mean alone.
"""
from pathlib import Path
import csv,sys,subprocess,hashlib
from concurrent.futures import ThreadPoolExecutor
from introgression import alignment
# Sister pair A,B and external relative C, with candidate allele exchange B-C.
followup={
 'Q18':('gibbon3','Ngab Nsik Ncon',0.008),
 'Q18alt':('gibbon3','Ncon Nsik Ngab',0.008),
}
trios={
 'genera':('gibbon3','Hleu Ssyn Hmol',0.016),
 'Nomascus':('gibbon3','Nleu Nsik Ngab',0.008),
 'south':('papionini3','Pkin Purs Pcyn',0.004),
 'southAlt':('papionini3','Pcyn Purs Pkin',0.004),
}
def run(g,model,src,wd,exe,long_run=False,extra=False):
    if extra:long_run=True
    key,taxa,prior=(followup if g in followup else trios)[g]
    seq,loci=alignment(src/key)
    a,b,c=taxa.split()
    folder=wd/g
    folder.mkdir(exist_ok=True,parents=True)
    (folder/'imap.txt').write_text(''.join(t+' '+t+'\n' for t in taxa.split()))
    with (folder/'loci.phy').open('w') as f:
        for r in loci:
            s,e=int(r['concat_start1'])-1,int(r['concat_end1'])
            print(3,e-s,file=f)
            for t in taxa.split():
                x=seq[t][s:e].decode()
                assert set(x)<=set('ACGT')
                print(t+'^'+t,x,file=f)
            print(file=f)
    def one(k):
        d=folder/(model+str(k));d.mkdir()
        phi=(['0.05','0.25','0.55','0.80'][k-1] if long_run else ['0.1','0.55'][k-1])
        incoming=f'H[&phi={phi},tau-parent=no]'
        if model=='MSC':tree=f'(({a},{b})S,{c})R;'
        elif model in ('forward','prior'):
            tree=f'(({a},({b})H[&tau-parent=yes])S,({incoming},{c})T)R;'
        elif model=='reverse':
            tree=f'(({a},({b},{incoming})T)S,({c})H[&tau-parent=yes])R;'
        else:raise ValueError(model)
        phi_setting='' if model=='MSC' else ('phiprior = 1 4\n' if model=='prior' else 'phiprior = 1 1\n')
        seed=int(hashlib.sha256((('extra/' if extra else 'long/' if long_run else '')+g+'/'+model+'/'+str(k)).encode()).hexdigest()[:7],16)+1
        text=f'''seed = {seed}
seqfile = ../loci.phy
Imapfile = ../imap.txt
jobname = out
speciesdelimitation = 0
speciestree = 0
species&tree = 3 {taxa}
               1 1 1
               {tree}
usedata = 1
nloci = {len(loci)}
cleandata = 0
thetaprior = invgamma 3 0.004
tauprior = invgamma 3 {prior}
{phi_setting}locusrate = 1 0 0 5 iid
finetune = 1
print = 1 0 0 0
burnin = {30000 if extra else 15000 if long_run else 5000}
sampfreq = 1
nsample = {200000 if extra else 80000 if long_run else 20000}
threads = 1
'''
        (d/'bpp.ctl').write_text(text)
        with (d/'run.log').open('w') as f:
            subprocess.run([exe,'--cfile','bpp.ctl'],cwd=d,stdout=f,stderr=subprocess.STDOUT,check=True)
        with (d/'out.mcmc.txt').open() as f:
            print('HEADER',g,model,k,next(f).strip(),flush=True)
            print('EXAMPLE',g,model,k,next(f).strip(),flush=True)
        print('PASS',g,model,k,tree,flush=True)
    with ThreadPoolExecutor(4) as pool:list(pool.map(one,[1,2,3,4] if long_run else [1,2]))
if __name__=='__main__':
    g,m,s,d,exe=sys.argv[1:6]
    run(g,m,Path(s),Path(d),Path(exe).resolve(),'--long' in sys.argv,'--extra' in sys.argv)

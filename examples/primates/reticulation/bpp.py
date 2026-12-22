#!/usr/bin/env python3
"""Matched BPP A01, A00 and conditional MSci fits on independent locus draws."""
from pathlib import Path
import sys,hashlib,gzip,shutil,subprocess,collections,time
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'conflict'))
import conflict_trees as ct
design={
 'south':('bab','Pkin Purs Pcyn'), 'south2':('bab','Pkin Purs YC2'),
 'white':('ape','Ngab Nsik Ncon'), 'white2':('ape','Ngab NS2 Ncon'),
 'north':('bab','Purs Pcyn Panu'), 'north2':('bab','Purs YC2 Panu'),
 'buff':('ape','Ngab Nann Nleu'), 'whiteAlt':('ape','Ncon Nsik Ngab'),
 'southAlt':('bab','Pcyn Purs Pkin')}
models=['A01','MSC','forward','reverse','prior']
def digest(x):return hashlib.sha256(x.encode()).hexdigest()
def prepare(what,part,src,root):
    g,taxa=design[what]
    p=src/g;seq=ct.fasta(p/'alignment.fa')
    rows=ct.read(p/'loci.tsv')
    d=root/(what+'_'+part);d.mkdir(parents=True,exist_ok=True)
    bychr=collections.defaultdict(list)
    for r in rows:bychr[int(r['chr'])].append(r)
    n=100//len(bychr);pick=[]
    begin=0 if part=='A' else n
    for c in sorted(bychr):
        z=sorted(bychr[c],key=lambda r:digest('reticulation3/'+g+'/'+r['anchor']))
        pick.extend(z[begin:begin+n])
    assert len(pick)==100
    (d/'imap.txt').write_text(''.join(t+' '+t+'\n' for t in taxa.split()))
    ct.write(d/'selection.tsv','anchor length chr',[[r[k] for k in ['anchor','length','chr']] for r in pick])
    with open(d/'loci.phy','w') as f:
        for r in pick:
            s,e=int(r['concat_start1'])-1,int(r['concat_end1'])
            print(3,e-s,file=f)
            for t in taxa.split():
                x=seq[t][s:e];assert set(x)<=set('ACGT')
                print(t+'^'+t,x,file=f)
            print(file=f)
    return d
def run(what,part,src,root,exe,draws,opts):
    d=prepare(what,part,src,root)
    g,taxa=design[what]
    prior=0.004 if g=='bab' else 0.008
    a,b,c=taxa.split()
    def one(k):
        wd=d/(('C' if model=='A01' else model)+str(k));wd.mkdir()
        phi=['0.05','0.25','0.55','0.80'][k-1]
        incoming=f'H[&phi={phi},tau-parent=no]'
        if model=='A01':tree=[f'(({a},{b}),{c});',f'(({a},{c}),{b});',f'(({c},{b}),{a});',f'(({a},{b}),{c});'][k-1]
        elif model=='MSC':tree=f'(({a},{b})S,{c})R;'
        elif model in ('forward','prior'):tree=f'(({a},({b})H[&tau-parent=yes])S,({incoming},{c})T)R;'
        elif model=='reverse':tree=f'(({a},({b},{incoming})T)S,({c})H[&tau-parent=yes])R;'
        else:raise ValueError(model)
        phi_setting='' if model in ('A01','MSC') else ('phiprior = 1 4\n' if model=='prior' else 'phiprior = 1 1\n')
        seed=int(digest(f'case3/{draws}/{what}/{part}/{model}/{k}')[:7],16)+1
        spec='1 0.25 0.2 0.1\nspeciesmodelprior = 1' if model=='A01' else '0'
        sample=' e' if model=='A01' else ''
        text=f'''seed = {seed}
seqfile = ../loci.phy
Imapfile = ../imap.txt
jobname = out
speciesdelimitation = 0
speciestree = {spec}
species&tree = 3 {taxa}
               1 1 1
               {tree}
usedata = 1
nloci = 100
cleandata = 0
thetaprior = invgamma 3 0.004{sample}
tauprior = invgamma 3 {prior}
{phi_setting}locusrate = 1 0 0 5 iid
finetune = 1
print = 1 0 0 0
burnin = {15000 if draws<=80000 else 30000}
sampfreq = 1
nsample = {draws}
threads = 1
'''
        (wd/'bpp.ctl').write_text(text)
        with open(wd/'run.log','w') as out:
            p=subprocess.run([exe,'--cfile','bpp.ctl'],cwd=wd,stdout=out,stderr=subprocess.STDOUT)
        if p.returncode:raise RuntimeError((wd/'run.log').read_text(errors='replace')[-800:])
        p=wd/'out.mcmc.txt'
        x=p.read_bytes()
        assert len(x.splitlines())==draws+1
        (wd/'out.mcmc.txt.gz').write_bytes(gzip.compress(x,compresslevel=2,mtime=0))
        p.unlink()
    for model in opts:
        start=time.time()
        with ThreadPoolExecutor(4) as pool:list(pool.map(one,range(1,5)))
        print('BPP',d.name,model,draws,round(time.time()-start,2),flush=True)
if __name__=='__main__':
    case,part,source,dest,exe,n=sys.argv[1:7]
    run(case,part,Path(source),Path(dest),Path(exe).resolve(),int(n),sys.argv[7:] or models)

#!/usr/bin/env python3
"""Independent locus panels with unconstrained A01 inference in each taxon set."""
import sys,csv,hashlib,subprocess,random,itertools,shutil
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
# The last species is an initial outgroup only. A01 may move it.
design={
 'Hylobates':('gibbon3','Hagi Hmue Hklo Hmol Hpil Hleu',.020),
 'Nomascus':('gibbon3','Nleu Nsik Ncon Ngab Hleu',.020),
 'genera':('gibbon3','Hmol Hleu Ssyn Nleu Hsap',.040),
 'Papio':('papionini3','Panu Pham Pkin Pcyn Purs Late',.012),
 'Macaca':('all','Mmul Mfas Mnem Panu',.020),
 'Aotus':('platyrrhini3','Anan Cimi Cjac Afus',.040),
 'Papio6':('plusP','Panu Pham Ppap Pkin Pcyn Purs Tgel',.012),
 'Nomascus5':('plusN','Nleu Nsik Ncon Ngab Nann Hleu',.020),
 'Macaca5':('plusM','Mmul Mfas Mnem Mcyc Mthi Panu',.020),
}
def read(p):
    with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
def ladder(order):
    t=order[0]
    for x in order[1:]:t='('+t+','+x+')'
    return t+';'
def digest(s):return hashlib.sha256(s.encode()).hexdigest()
def run(g,part,data,root,exe):
    source,taxa,scale=design[g]
    tips=taxa.split();n=len(tips)
    folder=data/source
    names={r['species']:r['code'] for r in read(folder/'taxa.tsv')}
    seq={}
    for line in open(folder/'alignment.fa'):
        if line.startswith('>'):
            t=names[line[1:].strip()];seq[t]=''
        else:seq[t]+=line.strip()
    positions=defaultdict(list)
    for r in read(folder/'loci.tsv'):
        s,e=int(r['concat_start1'])-1,int(r['concat_end1'])
        x=[seq[t][s:e] for t in tips]
        # Complete columns only. No use of informative-site counts or topology.
        mask=[i for i,z in enumerate(zip(*x)) if all(b in 'ACGT' for b in z)]
        if len(mask)<500:continue
        y=[''.join(z[i] for i in mask) for z in x]
        positions[int(r['chr'])].append((r['anchor'],y))
    assert len(positions)==22
    chosen=[];extras=[]
    for c in sorted(positions):
        queue=sorted(positions[c],key=lambda r:digest('local-v1/'+g+'/'+r[0]))
        take=min(len(queue)//2,4)
        assert take>0,(g,c,len(queue))
        chosen+=queue[:take] if part=='A' else queue[take:2*take]
        extras+=queue[2*take:]
    need=88-len(chosen)
    if need:
        extras.sort(key=lambda r:digest('fill-v1/'+g+'/'+r[0]))
        chosen+=extras[:need] if part=='A' else extras[need:2*need]
    assert len(chosen)==88
    tag=g+'_'+part
    d=root/tag;d.mkdir(parents=True)
    (d/'imap.txt').write_text(''.join(t+' '+t+'\n' for t in tips))
    with open(d/'loci.phy','w') as f,open(d/'selection.tsv','w') as a:
        print('anchor\tlength',file=a)
        for k,y in chosen:
            print(k,len(y[0]),sep='\t',file=a)
            print(n,len(y[0]),file=f)
            for t,s in zip(tips,y):print(t+'^'+t,s,file=f)
            print('',file=f)
    starts=[]
    for i in range(1,5):
        ing=tips[:-1].copy()
        rng=random.Random(1171+i)
        if i==2:ing.reverse()
        if i>=3:rng.shuffle(ing)
        while ladder(ing+tips[-1:]) in starts:
            rng.shuffle(ing)
        tree=ladder(ing+tips[-1:])
        # Different rooted ladders (order of the initial pair is immaterial).
        starts.append(tree)
    def shape(t):
        a=t.replace('(','').replace(')','').replace(';','').split(',')
        return tuple(sorted(a[:2])+a[2:])
    if len(set(map(shape,starts)))<min(4,3 if n==4 else 4):
        choices=[]
        for o in itertools.permutations(tips[:-1]):
            tree=ladder(list(o)+tips[-1:])
            if shape(tree) not in list(map(shape,choices)):choices.append(tree)
        starts=choices[:4]
    if n==4:
        # The fourth start has a different root.
        starts=starts[:3]+[ladder([tips[-1]]+tips[:-1])]
    assert len(starts)==len(set(map(shape,starts)))==4
    def one(i):
        wd=d/('C'+str(i));wd.mkdir()
        seed=1+int(digest('chain/'+tag+'/'+str(i))[:7],16)
        text=f'''seed = {seed}
seqfile = ../loci.phy
Imapfile = ../imap.txt
jobname = out
speciesdelimitation = 0
speciestree = 1 0.25 0.2 0.1
speciesmodelprior = 1
species&tree = {n} {taxa}
               {' '.join(['1']*n)}
               {starts[i-1]}
usedata = 1
nloci = {len(chosen)}
cleandata = 0
thetaprior = invgamma 3 0.004 e
tauprior = invgamma 3 {scale}
locusrate = 1 0 0 5 iid
finetune = 1
print = 1 0 0 0
burnin = 8000
sampfreq = 1
nsample = 40000
threads = 1
'''
        (wd/'bpp.ctl').write_text(text)
        with open(wd/'run.log','w') as out:
            subprocess.run([exe,'--cfile','bpp.ctl'],cwd=wd,stdout=out,stderr=subprocess.STDOUT,check=True)
        assert sum(1 for t in open(wd/'out.mcmc.txt') if t.strip())==40001
        print('PASS',tag,i,seed,starts[i-1],flush=True)
    with ThreadPoolExecutor(4) as pool:list(pool.map(one,range(1,5)))
if __name__=='__main__':
    g,part,src,dest,exe=sys.argv[1:]
    assert part in ['A','B']
    run(g,part,Path(src),Path(dest),Path(exe).resolve())

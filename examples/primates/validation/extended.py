#!/usr/bin/env python3
"""Independent A01 sensitivities for difficult clades and a relaxed-clock backbone."""
from pathlib import Path
import sys,csv,shutil,subprocess,json
from types import SimpleNamespace
from concurrent.futures import ThreadPoolExecutor
base=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(base),str(Path('scripts').resolve())]
import mumsyn as ga, coalescent as co

group,folder,dest,exe=sys.argv[1:]
src,out=Path(folder),Path(dest)
out.mkdir(parents=True,exist_ok=False)
for name in ('loci.phy','imap.txt','loci.tsv'):
    shutil.copyfile(src/name,out/name)
assert group in ('gibbon','papionini','platyrrhini','backbone')
seeds=[362617,590641]
if group=='backbone':
    order=co.PARAMS[group][0].split()
    starts=[co.ladder(order),co.ladder(order[-2::-1]+order[-1:])]
elif group=='papionini':
    starts=['((((((Pcyn,Purs),Pkin),(Panu,Pham)),Late),((Caty,Ctor),(Mleu,Msph))),Mmul);',
            '((((((Pkin,Purs),Pcyn),(Panu,Pham)),Late),((Caty,Ctor),(Mleu,Msph))),Mmul);']
elif group=='platyrrhini':
    a='((Afus,Ahyb),Apal)'
    p='(Ccal,Pcup)'
    c='(Cimi,Sbol)'
    m='((Cjac,Lros),Soed)'
    starts=[f'((((({c},Anan),{m}),{a}),{p}),Hsap);',f'((((({m},Anan),{c}),{a}),{p}),Hsap);']
else:
    h='(Hpil,((Hmol,Hklo),(Hagi,Hmue)))'
    n='(((Nleu,Nsik),Ncon),Ngab)'
    starts=[f'(({h},({n},(Hleu,Ssyn))),Hsap);',f'(({n},({h},(Hleu,Ssyn))),Hsap);']
names,_,co.theta,co.tau,_,co.seed=co.PARAMS[group]
co.tips=names.split()
co.starts=starts
co.ga=ga
draws={"backbone":10000,"platyrrhini":32000}.get(group,50000)
burn=5000 if group=='backbone' else 10000
co.args=SimpleNamespace(out=out,samples=draws,burnin=burn,prepare=True,group=group)
rows=list(csv.DictReader(open(out/'loci.tsv'),delimiter='\t'))
co.result=dict(group=group,loci=len(rows),bp=sum(int(r['length']) for r in rows),requested_draws=draws,burnin=burn,seeds=seeds)
binary=str(Path(shutil.which(exe)).resolve())
def execute(i):
    assert co.run(i)=='prepared'
    wd=out/('A01_'+str(i+1))
    ctl=wd/'bpp.ctl'
    text=ctl.read_text()
    assert text.startswith('seed = ')
    if group=='backbone':
        text+='model = GTR\nclock = 2 10 100 5 iid G\n'
    ctl.write_text('seed = '+str(seeds[i])+'\n'+text.split('\n',1)[1])
    with open(wd/'bpp.log','w') as log:
        subprocess.run([binary,'--cfile','bpp.ctl'],cwd=wd,stdout=log,stderr=subprocess.STDOUT,check=True,timeout=4300)
with ThreadPoolExecutor(2) as pool:list(pool.map(execute,[0,1]))
co.compare()
with open(out/'clades.tsv') as f:
    r=csv.DictReader(f,delimiter='\t');fields=r.fieldnames;rows=list(r)
with open(out/'clades.tsv','w') as f:
    w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n')
    w.writeheader()
    for r in rows:
        for i in '12':
            if float(r['PP'+i]) in (0.,1.):r['ESS'+i]='NA'
        w.writerow(r)
co.summary(status='complete')
print('PASS sensitivity',group,co.result['max_PP_difference'],co.result['unrooted_RF'])

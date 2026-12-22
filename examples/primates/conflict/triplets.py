#!/usr/bin/env python3
"""Subset matched local panels for searches across all three rooted triplets."""
import sys,re,subprocess,hashlib,shutil,random
from pathlib import Path
from integrate import run
series={
 'north':('Papio6','Panu Ppap Pham',.003),
 'south':('Papio6','Pkin Purs Pcyn',.004),
 'ape':('genera','Hleu Ssyn Nleu',.016),
 'crested':('Nomascus5','Nsik Ncon Ngab',.008),
 'smallapes':('Hylobates','Hklo Hmol Hagi',.008),
 'macaques':('Macaca5','Mmul Mnem Mthi',.008),
 'night':('Aotus','Anan Cimi Cjac',.024),
}
if __name__=='__main__':
    name,part,src,dest,exe=sys.argv[1:]
    group,labels,scale=series[name]
    tips=labels.split()
    prev=Path(src)/(group+'_'+part)
    tag=name+'_'+part
    sub=Path('subset')/tag
    sub.mkdir(parents=True)
    shutil.copyfile(prev/'selection.tsv',sub/'selection.tsv')
    (sub/'imap.txt').write_text(''.join(t+' '+t+'\n' for t in tips))
    rows=iter(x for x in open(prev/'loci.phy') if x.strip())
    with (sub/'loci.phy').open('w') as f:
        for h in rows:
            n,L=map(int,h.split());seq=dict(next(rows).split() for _ in range(n))
            print(3,L,file=f)
            for t in tips:print(t+'^'+t,seq[t+'^'+t],file=f)
            print(file=f)
    for i in range(4):
        a,b,c=[tips[(i+j)%3] for j in range(3)]
        start=f'(({a},{b}),{c});'
        folder=sub/('C'+str(i+1));folder.mkdir()
        ctl=(prev/f'C{i+1}'/'bpp.ctl').read_text()
        p=ctl.index('species&tree')
        ctl=ctl[:p]+f'species&tree = 3 {labels}\n               1 1 1\n               {start}\n'+ctl[ctl.index('usedata ='):]
        seed=int(hashlib.sha256(('triplet/'+tag+'/'+str(i)).encode()).hexdigest()[:7],16)+1
        ctl=re.sub('(?m)^seed = .+$','seed = '+str(seed),ctl)
        ctl=re.sub('(?m)^tauprior = .+$','tauprior = invgamma 3 '+str(scale),ctl)
        (folder/'bpp.ctl').write_text(ctl)
    run(tag,Path('subset'),Path(dest),Path(exe).resolve())

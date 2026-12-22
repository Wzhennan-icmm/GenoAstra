#!/usr/bin/env python3
"""Cross the two historical starts with two SNL probabilities on exactly the same data."""
from pathlib import Path
import shutil,subprocess,re,sys
def run(inputdir,out,k,exe,integrate=False):
    src=Path(inputdir)
    start=(k-1)%2+1
    w=Path(out)/'full216'
    w.mkdir(exist_ok=True,parents=True)
    for f in ('loci.phy','imap.txt','loci.tsv','taxa.tsv'):
        if not (w/f).exists():shutil.copyfile(src/f,w/f)
    a=w/f'C{k}'
    a.mkdir()
    ctl=(src/f'A01_{start}/bpp.ctl').read_text()
    assert 'nloci = 216' in ctl and 'threads = 3' in ctl
    settings={'seed':(94151,174517,430523,776143)[k-1], 'burnin':5000,'nsample':15000,'sampfreq':1,
              'speciestree':'1 0.4 0.2 0.1' if k<=2 else '1 0.1 0.2 0.1'}
    for key,value in settings.items():
        ctl,n=re.subn('(?m)^'+key+r' = .+$',key+' = '+str(value),ctl)
        assert n==1
    if integrate:
        assert 'thetaprior = invgamma 3 0.004 e' in ctl
        ctl=ctl.replace('thetaprior = invgamma 3 0.004 e','thetaprior = invgamma 3 0.004 int')
    (a/'bpp.ctl').write_text(ctl)
    with (a/'run.log').open('w') as f:
        subprocess.run([str(Path(exe).resolve()),'--cfile','bpp.ctl'],cwd=a,stdout=f,stderr=subprocess.STDOUT,check=True)
    assert sum(1 for t in open(a/'out.mcmc.txt') if t.strip())==15001
    print('PASS full216',k,start,settings)
if __name__=='__main__':
    run(sys.argv[1],sys.argv[2],int(sys.argv[3]),sys.argv[4],'--integrate' in sys.argv)

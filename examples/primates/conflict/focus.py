#!/usr/bin/env python3
"""Independent longer runs on the four focal taxon sets."""
import hashlib,sys,gzip,re,subprocess,shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
sys.path.insert(0,str(Path('scripts').resolve()))
import mumsyn as ga
@lru_cache(maxsize=40000)
def topo(t):
    return ga.canon_rooted(ga.parse_newick(t))+';'
def clean(s):return topo(re.sub(r'\s*[#:]\s*[0-9.eE+-]+','',s.strip()))
def run(tag,src,dest,exe):
    folder=dest/tag
    folder.mkdir(parents=True)
    for f in ('loci.phy','imap.txt','selection.tsv'):shutil.copyfile(src/tag/f,folder/f)
    def chain(k):
        d=folder/f'C{k}'
        d.mkdir()
        old=(src/tag/d.name/'bpp.ctl').read_text()
        assert 'thetaprior = invgamma 3 0.004 e' in old and 'nsample = 40000' in old
        ctl=old.replace('thetaprior = invgamma 3 0.004 e','thetaprior = invgamma 3 0.004 int').replace('nsample = 40000','nsample = 800000')
        seed=1+int(hashlib.sha256(('extended/'+tag+'/'+str(k)).encode()).hexdigest()[:7],16)
        ctl=re.sub('(?m)^seed = .+
        with open(d/'run.log','w') as f:
            subprocess.run([exe,'--cfile','bpp.ctl'],cwd=d,stdout=f,stderr=subprocess.STDOUT,check=True)
        start=clean(next(s for s in ctl.splitlines() if s.strip().startswith('(')))
        with open(d/'out.mcmc.txt') as f:
            rows=[clean(s) for s in f if s.strip()]
        assert len(rows)==800001 and rows[0]==start
        assert sum(t[0] for t in ga.parse_bpp_a01(str(d/'out.txt'))['trees'])==len(rows)
        (d/'trees.nwk.gz').write_bytes(gzip.compress(('\n'.join(rows[1:])+'\n').encode(),mtime=0))
        print('PASS',tag,k,len(set(rows[1:])),flush=True)
    with ThreadPoolExecutor(4) as pool:list(pool.map(chain,range(1,5)))
if __name__=='__main__':
    run(sys.argv[1],Path(sys.argv[2]),Path(sys.argv[3]),Path(sys.argv[4]).resolve())
,'seed = '+str(seed),ctl.replace('burnin = 8000','burnin = 20000'))
        (d/'bpp.ctl').write_text(ctl)
        with open(d/'run.log','w') as f:
            subprocess.run([exe,'--cfile','bpp.ctl'],cwd=d,stdout=f,stderr=subprocess.STDOUT,check=True)
        start=clean(next(s for s in ctl.splitlines() if s.strip().startswith('(')))
        with open(d/'out.mcmc.txt') as f:
            rows=[clean(s) for s in f if s.strip()]
        assert len(rows)==800001 and rows[0]==start
        assert sum(t[0] for t in ga.parse_bpp_a01(str(d/'out.txt'))['trees'])==len(rows)
        (d/'trees.nwk.gz').write_bytes(gzip.compress(('\n'.join(rows[1:])+'\n').encode(),mtime=0))
        print('PASS',tag,k,len(set(rows[1:])),flush=True)
    with ThreadPoolExecutor(4) as pool:list(pool.map(chain,range(1,5)))
if __name__=='__main__':
    run(sys.argv[1],Path(sys.argv[2]),Path(sys.argv[3]),Path(sys.argv[4]).resolve())

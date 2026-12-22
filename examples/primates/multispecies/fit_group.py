#!/usr/bin/env python3
"""Run an equal-length four-chain series. Recover exactly matching existing controls."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys,zipfile,subprocess,shutil
base=Path(__file__).resolve().parents[1]
g,exe=sys.argv[1:3]
source=base/'validation/results'
dest=Path('data')/g
binary=Path(exe).resolve()
def run(k):
    d=dest/('A01_'+str(k))
    if g.endswith('1') and k<=2:
        original=source/'data'/g[:-1]/d.name
        assert (original/'bpp.ctl').read_bytes()==(d/'bpp.ctl').read_bytes()
        with zipfile.ZipFile(source/'PrimateValidation.zip') as z:
            (d/'draws.nwk').write_bytes(z.read('PrimateValidation/data/'+g[:-1]+'/'+d.name+'/draws.nwk'))
    else:
        with open(d/'run.log','w') as log:
            subprocess.run([binary,'--cfile','bpp.ctl'],cwd=d,stdout=log,stderr=subprocess.STDOUT,check=True)
    out=Path('fit')/g/d.name
    out.mkdir(parents=True)
    for f in ('out.txt','out.mcmc.txt','draws.nwk'):
        if (d/f).is_file():shutil.copyfile(d/f,out/f)
    print('PASS',g,k,flush=True)
with ThreadPoolExecutor(4) as pool:list(pool.map(run,range(1,5)))

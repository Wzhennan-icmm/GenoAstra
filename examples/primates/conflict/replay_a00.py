#!/usr/bin/env python3
"""Restore all conditional-history draws from archived controls in a fresh directory."""
import gzip,sys,subprocess,shutil,tempfile
from pathlib import Path
root=Path(sys.argv[1]).resolve()
bpp=shutil.which('bpp')
assert bpp
for p in sorted(root.glob('models/*/fit/*/*/bpp.ctl')):
    wd=p.parent
    compressed=wd/'out.mcmc.txt.gz'
    if compressed.exists():continue
    # BPP samples may differ across software builds and architectures.
    with tempfile.TemporaryDirectory(dir=wd.parent) as tmp:
        work=Path(tmp)
        shutil.copy(p,work/'bpp.ctl')
        with (work/'run.log').open('w') as log:
            status=subprocess.run([bpp,'--cfile','bpp.ctl'],cwd=work,stdout=log,stderr=subprocess.STDOUT)
        if status.returncode:raise RuntimeError(str(p)+'\n'+(work/'run.log').read_text()[-1500:])
        raw=(work/'out.mcmc.txt').read_bytes()
        count=int(next(s for s in p.read_text().splitlines() if s.startswith('nsample =')).split('=')[1])
        assert len(raw.splitlines())==count+1
        (work/'out.mcmc.txt.gz').write_bytes(gzip.compress(raw,mtime=0))
        (work/'out.mcmc.txt.gz').rename(compressed)
    print('Generated',compressed,flush=True)
assert len(list(root.glob('models/*/fit/*/*/out.mcmc.txt.gz')))==132

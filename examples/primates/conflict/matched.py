#!/usr/bin/env python3
"""Isolate the effect of marginalizing theta, holding chain length and inputs fixed."""
import sys,shutil,gzip
from pathlib import Path
from monitor import main,write
from conflict_trees import read
def compare(root):
    fitted=root/'estimate'/'fit';integ=root/'integrated'/'fit'
    panels=sorted(p.name for p in fitted.iterdir() if p.is_dir())
    assert len(panels)==18
    short=root/'short'/'fit'
    assert not short.exists()
    for tag in panels:
        p=fitted/tag;q=integ/tag;dest=short/tag
        dest.mkdir(parents=True)
        for f in ['selection.tsv','loci.phy','imap.txt']:
            assert (p/f).read_bytes()==(q/f).read_bytes(),(p,f)
        shutil.copyfile(q/'selection.tsv',dest/'selection.tsv')
        for c in ['C1','C2','C3','C4']:
            (dest/c).mkdir()
            ctl=(q/c/'bpp.ctl').read_text()
            text=ctl.replace('nsample = 200000','nsample = 40000')
            assert text.replace('invgamma 3 0.004 int','invgamma 3 0.004 e')==(p/c/'bpp.ctl').read_text()
            (dest/c/'bpp.ctl').write_text(text)
            with gzip.open(q/c/'trees.nwk.gz','rb') as f:
                z=f.read().splitlines()
            assert len(z)==200000
            (dest/c/'trees.nwk.gz').write_bytes(gzip.compress(b'\n'.join(z[:40000])+b'\n',mtime=0))
    records=[]
    for label in ('estimate','short','integrated','triplets'):
        folder=root/label;report=folder/'report'
        sys.argv=['monitor.py',str(folder/'fit'),str(report)]
        main()
        rows=read(report/'summary.tsv')
        assert len(rows)==(14 if label=='triplets' else 18)
        records.extend([[label,*r.values()] for r in rows])
        print('COUNTS',label,*[sum(r['status']==s for r in rows) for s in ('passes_screen','concentrated','invariant','discordant')])
        for row in read(report/'panels.tsv'):
            print('MATCH',label,*row.values())
        if label in ('integrated','triplets'):
            for r in read(report/'chains.tsv'):
                print('MODE',label,*[r[k] for k in ['panel','chain','mode_frequency','mode']])
    write(root/'comparison.tsv',['run',*rows[0].keys()],records)
    shutil.rmtree(short)
if __name__=='__main__':compare(Path(sys.argv[1]))

#!/usr/bin/env python3
"""Build direct GenoAstra chromosome comparisons using independent marker sketches."""
from pathlib import Path
import os,csv,sys,itertools,gzip,shutil
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
sys.path.insert(0,str(Path('scripts').resolve()))
import mumsyn as ga
base=Path(__file__).resolve().parents[1]
manifest=Path(os.environ.get('GENOASTRA_PANEL',base/'validation/results/wga'))
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,heads,rows):
    with p.open('w') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(heads.split())
        w.writerows(rows)
codes=[r['code'] for r in read(manifest/'panel.tsv')]
chrom=defaultdict(list)
length={}
for r in read(manifest/'chromosomes.tsv'):
    c,s=r['code'],r['sequence']
    chrom[c].append(s)
    length[c,s]=int(r['length'])
def run(pair):
    a,b=pair
    name=raw/(a+'_'+b)
    mark=name.with_suffix('.counts').read_text().split()
    assert mark[:2]==[a,b]
    runs=[]
    with gzip.open(name.with_suffix('.runs.gz'),'rt') as f:
        for l in f:
            i,x,y,j,u,v,rev,n=map(int,l.split())
            r,q=chrom[a][i],chrom[b][j]
            assert n>=3 and 1<=x<y<=length[a,r] and 1<=u<v<=length[b,q] and rev in (0,1)
            # These are spans, not estimates of base identity.
            runs.append(ga.Aln(r,q,x,y,u,v,'-' if rev else '+',0))
    assert len(runs)==int(mark[3])
    blocks=ga.build_blocks(runs,500000,100000,3,lookback=24)
    assert blocks
    result=[[a,b]+[t[k] for k in ('r','rs','re','q','qs','qe','strand','n')] for t in blocks]
    print('PAIR',*mark,len(result),flush=True)
    return mark+[len(result)],result
if __name__=='__main__':
    raw,out=map(Path,sys.argv[1:3]);out.mkdir(exist_ok=True,parents=True)
    for f in ('chromosomes.tsv','panel.tsv'):shutil.copyfile(manifest/f,out/f)
    write(out/'sketches.tsv','code chromosomes sampled_occurrences sampled_unique',[(raw/(t+'.counts')).read_text().strip().split() for t in codes])
    links=[];pairs=[]
    with ProcessPoolExecutor(4) as pool:
        for counts,items in pool.map(run,itertools.combinations(codes,2)):
            links.extend(items);pairs.append(counts)
    assert len(pairs)==len(codes)*(len(codes)-1)//2
    write(out/'links.tsv','a b r rs re q qs qe strand n',links)
    write(out/'direct.tsv','a b anchors runs blocks',pairs)
    shutil.copyfile(raw/'common.tsv.gz',out/'common.tsv.gz')
    print('PASS pairs',len(pairs),'blocks',len(links),flush=True)

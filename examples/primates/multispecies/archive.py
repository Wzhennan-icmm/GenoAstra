#!/usr/bin/env python3
"""Verify all inputs and compressed traces, then archive only the files needed for reuse."""
from pathlib import Path
import csv,zipfile,hashlib,shutil,gzip,sys,collections
base=Path(__file__).resolve().parent
src,dest=map(Path,sys.argv[1:3])
dest.mkdir(parents=True)
pack=dest/'PrimateMultispecies.zip'
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def manifest(path):
    return ''.join(sha(p)+'  '+p.relative_to(path).as_posix()+'\n' for p in sorted(path.rglob('*')) if p.is_file())
def copy(p,path):
    out=dest/path
    out.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(p,out)
summary=read(src/'report/summary.tsv')
assert len(summary)==13 and sum(int(r['chains']) for r in summary)==44
ntraces=0
for r in summary:
    g=r['panel']
    wd=src/'data'/g
    codes={z['code']:z['species'] for z in read(wd/'taxa.tsv')}
    assert len(codes)==int(r['species'])
    seq={}
    for x in (wd/'alignment.fa').read_text().splitlines():
        if x.startswith('>'):
            t=x[1:]
            assert t not in seq
            seq[t]=''
        else:seq[t]+=x.strip()
    assert set(seq)==set(codes.values())
    loci=read(wd/'loci.tsv')
    assert len(loci)==int(r['loci'])
    it=iter(x for x in (wd/'loci.phy').read_text().splitlines() if x.strip())
    end=0
    for z in loci:
        n,w=map(int,next(it).split())
        assert int(z['concat_start1'])==end+1 and int(z['concat_end1'])==end+w
        present=set()
        for _ in range(n):
            code,s=next(it).split()
            name=codes[code.split('^')[-1]]
            assert name not in present and seq[name][end:end+w]==s and len(s)==w
            present.add(name)
        assert all(seq[t][end:end+w]=='-'*w for t in set(seq)-present)
        end+=w
    assert next(it,None) is None and end==int(r['sites']) and all(len(v)==end for v in seq.values())
    for i in range(1,int(r['chains'])+1):
        w=wd/('A01_'+str(i))
        ctl=(w/'bpp.ctl').read_text().splitlines()
        assert 'nloci = '+r['loci'] in ctl and 'nsample = '+r['draws_per_chain'] in ctl
        with gzip.open(w/'draws.nwk.gz','rt') as f:counts=collections.Counter(s.strip() for s in f)
        assert sum(counts.values())==int(r['draws_per_chain'])
        assert counts[(w/'mode.nwk').read_text().strip()]==max(counts.values())
        ntraces+=sum(counts.values())
        for f in ['mode.nwk','bpp.ctl']:copy(w/f,(w/f).relative_to(src))
    for f in ['ml.json','tree.nwk','loci.tsv','taxa.tsv']:copy(wd/f,(wd/f).relative_to(src))
assert ntraces==760000
print('VERIFY retained trees',ntraces,'panels',len(summary))
for p in (src/'data').glob('*.tsv'):
    if p.name!='pool.tsv':copy(p,p.relative_to(src))
for p in (src/'report').iterdir():copy(p,p.relative_to(src))
for level in ('2','3'):
    p=src/'au'/level/'tests.tsv'
    assert len({r['test'] for r in read(p)})==4
    copy(p,p.relative_to(src))
copy(base.parent/'validation/results/AU/fresh/tests.tsv','au/1/tests.tsv')
for p in ('panel.tsv','assemblies.tsv'):copy(base.parent/p,p)
with zipfile.ZipFile(pack,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as out:
    entries={}
    def add(p,path):
        name='PrimateMultispecies/'+str(path).replace('\\','/')
        assert name not in entries
        entries[name]=sha(p)
        out.write(p,name)
    for p in sorted(dest.rglob('*')):
        if p.is_file() and p!=pack:add(p,p.relative_to(dest))
    for p in sorted((src/'data').rglob('*')):
        if p.name in ('pool.tsv','loci.phy','alignment.fa','imap.txt','draws.nwk.gz','ml.iqtree'):
            add(p,p.relative_to(src))
    for p in sorted((src/'au').rglob('*')):
        if p.name in ('candidates.nwk','au.iqtree') or p.suffix=='.constraint':add(p,p.relative_to(src))
    for p in sorted((base/'atlas').rglob('*')):
        if p.is_file():add(p,p.relative_to(base))
    for p in sorted(base.iterdir()):
        if p.suffix in ('.md','.py','.cpp','.sh'):add(p,'scripts/'+p.name)
    out.writestr('PrimateMultispecies/SHA256SUMS',''.join(d+'  '+k.split('/',1)[1]+'\n' for k,d in sorted(entries.items())))
assert pack.stat().st_size<95000000
with zipfile.ZipFile(pack) as z:
    assert z.testzip() is None
    for k,d in entries.items():assert hashlib.sha256(z.read(k)).hexdigest()==d
(dest/'SHA256SUMS').write_text(manifest(dest))
print('PASS checked files',len(entries),'size',pack.stat().st_size,sha(pack))

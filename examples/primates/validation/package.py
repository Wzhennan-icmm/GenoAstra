#!/usr/bin/env python3
"""Publish validated summaries and an analysis archive, excluding genome FASTAs."""
import csv,hashlib,sys,shutil,zipfile,gzip,json
from pathlib import Path
from xml.etree import ElementTree as ET
base=Path(__file__).resolve().parent
stage=Path(sys.argv[1])
out=base/'results'
out.mkdir(exist_ok=False)
def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()
def rows(path):
    with open(path) as f:return list(csv.DictReader(f,delimiter='\t'))
def copy(p,r):
    target=out/r
    target.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(p,target)
def checksums(root):
    return ''.join(sha(f)+'  '+str(f.relative_to(root))+'\n' for f in sorted(root.rglob('*')) if f.is_file() and f.name!='SHA256SUMS')
for source in ('data','wga','figures','comparison','AU','neighbours','extra'):
    for p in sorted((stage/source).rglob('*')):
        if not p.is_file():continue
        rel=p.relative_to(stage)
        if p.name in ('draws.nwk','pool.tsv','displayed_blocks.tsv'):continue
        if p.suffix in ('.tsv','.svg','.json','.nwk','.pdf','.png','.ctl','.constraint') or p.name=='imap.txt':
            if p.suffix=='.pdf' and source!='figures':continue
            if p.suffix=='.svg':ET.parse(p)
            copy(p,rel)
for item in ('data/pool.tsv','figures/displayed_blocks.tsv'):
    with gzip.open(out/(item+'.gz'),'wb',compresslevel=6) as f:f.write((stage/item).read_bytes())
for item in ('panel.tsv','assemblies.tsv','ncbi.tsv','reference.nwk'):
    copy(base.parent/item,'inputs/'+item)
with gzip.open(out/'wga/anchors.tsv.gz','wt') as f:
    sources=sorted((stage/'maps').rglob('*.anchors.tsv'))
    assert len(sources)==11
    for i,p in enumerate(sources):
        with open(p) as fi:
            header=next(fi)
            if i==0:f.write(header)
            shutil.copyfileobj(fi,f)
assert len(list((out/'figures/native').glob('*.svg')))==11
assert len(rows(out/'wga/panel.tsv'))==12
assert len(rows(out/'data/mapping.tsv'))==55
assert len(rows(out/'figures/recovery.tsv'))==55
for name in ('primates','stability'):
    for fmt in ('svg','png','pdf'):
        assert (out/'figures'/(name+'.'+fmt)).stat().st_size>2000
assert len(rows(out/'neighbours/logL.tsv'))==384
checks=rows(out/'neighbours/neighbours.tsv')
assert len(checks)>0
for split in {r['tested_split'] for r in checks}:
    batch=[r for r in checks if r['tested_split']==split]
    assert len(batch)==3 and abs(sum(float(r['locus_RELL']) for r in batch)-1)<.0001
assert len(rows(out/'data/summary.tsv'))==7
for k in ['prior','fresh']:
    tests=rows(out/'AU'/k/'tests.tsv')
    assert len(tests)>=15 and len({x['test'] for x in tests})==5
    for t in tests:assert 0<=float(t['p_AU'].lstrip('<>'))<=1
for x in rows(out/'data/summary.tsv'):
    p=out/'data'/x['panel']
    m=json.loads((p/'ml.json').read_text())
    assert int(x['tips'])==m['tips'] and int(x['sites'])==m['sites']
    if x['panel']=='all':continue
    s=json.loads((p/'summary.json').read_text())
    assert s['status']=='complete' and s['bp']==m['sites']
    for j in '12':
        assert sum(1 for _ in open(stage/'data'/x['panel']/('A01_'+j)/'draws.nwk'))==s['requested_draws']
        assert s['initial_records_removed_'+j]==1
for group in ['papionini','gibbon','platyrrhini','backbone']:
    target={'platyrrhini':32000,'backbone':10000}.get(group,50000)
    p=out/'extra'/group
    s=json.loads((p/'summary.json').read_text())
    assert s['status']=='complete' and s['requested_draws']==target
    assert (stage/'extra'/group/'loci.phy').read_bytes()==(stage/'data'/group/'loci.phy').read_bytes()
    for j in '12':
        assert sum(1 for _ in open(stage/'extra'/group/('A01_'+j)/'draws.nwk'))==target
        assert s['initial_records_removed_'+j]==1
for label in ('data/summary.tsv','figures/summary.tsv','AU/fresh/tests.tsv','AU/prior/tests.tsv'):
    print((out/label).read_text(),flush=True)
zpath=out/'PrimateValidation.zip'
with zipfile.ZipFile(zpath,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for f in sorted(out.rglob('*')):
        if f.is_file() and f!=zpath and f.suffix!='.png':
            z.write(f,Path('PrimateValidation')/f.relative_to(out))
    for f in sorted(stage.rglob('*')):
        if not f.is_file():continue
        if f.name in ('alignment.fa','loci.phy','draws.nwk','ml.iqtree','au.iqtree','input.fa','scores.iqtree'):
            z.write(f,Path('PrimateValidation')/f.relative_to(stage))
    for f in sorted(base.glob('*.py'))+[base/'run.sh']:
        z.write(f,'PrimateValidation/code/'+f.name)
    z.write(base/'README.md','PrimateValidation/README.md')
    lines=[hashlib.sha256(z.read(k)).hexdigest()+'  '+k.split('/',1)[1] for k in sorted(z.namelist())]
    z.writestr('PrimateValidation/SHA256SUMS','\n'.join(lines)+'\n')
with zipfile.ZipFile(zpath) as z:
    assert z.testzip() is None and len(z.namelist())==len(set(z.namelist()))
    assert sum(k.endswith('/draws.nwk') for k in z.namelist())==20
    assert sum(k.endswith('/alignment.fa') for k in z.namelist())==7
    print('VERIFY ZIP',len(z.namelist()),zpath.stat().st_size,sha(zpath))
assert zpath.stat().st_size<98000000
(out/'SHA256SUMS').write_text(checksums(out))
print('PASS',len(list(out.rglob('*'))),'entries')

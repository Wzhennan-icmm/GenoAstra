#!/usr/bin/env python3
"""Bundle reviewed tables and fitted sequences. Exclude genome FASTAs, raw job logs and caches."""
import hashlib,sys,zipfile,shutil,gzip,csv,json,subprocess
from pathlib import Path
from xml.etree import ElementTree as ET
stage=Path(sys.argv[1])
source=Path(__file__).parent
out=source/'results'
out.mkdir(exist_ok=False)
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def copy(a,b):
    b.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(a,b)
def include(p):
    return p.suffix in ('.tsv','.svg','.nwk','.ctl','.json','.md','.phy','.fa','.iqtree') or p.name in ('imap.txt','version.txt','blocks.tsv.gz')
for p in sorted(stage.rglob('*')):
    rel=p.relative_to(stage)
    if not p.is_file() or not include(p) or p.name=='out.compressed-aln.phy':continue
    if p.suffix in ('.fa','.phy','.iqtree') or p.name in ('blocks.tsv.gz','draws.nwk'):continue
    if p.suffix=='.svg':
        ET.parse(p)
    copy(p,out/rel)
for p in (out/'current/atlas/atlas.svg',out/'current/atlas/chr1.svg',out/'archive/atlas/atlas.svg',out/'chr1/ribbons.svg'):
    subprocess.run(['rsvg-convert','-w','1960',str(p),'-o',str(p.with_suffix('.png'))],check=True)
# Publish coordinate tables individually as well as in the self-contained analysis zip.
for name in ('current','archive','chr1'):
    for suffix in ['blocks.tsv.gz','anchors.tsv.gz']:
        p=stage/name/suffix
        if p.exists():
            assert p.stat().st_size < 49000000
            copy(p,out/name/suffix)
for f in [source/'reference.nwk',source/'assemblies.tsv',source/'panel.tsv',source/'archive.tsv',source/'ncbi.tsv']:
    copy(f,out/'inputs'/f.name)
with zipfile.ZipFile(out/'Primate55.zip','w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for f in sorted(out.rglob('*')):
        if f.is_file() and f.suffix not in ('.png','.zip') and f.name!='anchors.tsv.gz':
            z.write(f,Path('Primate55')/f.relative_to(out))
    for p in sorted(stage.rglob('*')):
        if p.name in ('alignment.fa','loci.phy','ml.iqtree','draws.nwk'):
            z.write(p,Path('Primate55')/p.relative_to(stage))
        if p.name=='out.mcmc.txt' and 'networks' in p.parts:
            with p.open() as f:
                h=next(f).strip().split()
                j=next(i for i,k in enumerate(h) if k.lower().startswith('phi'))
                values=[line.split()[j] for line in f if line.strip()]
            z.writestr(str(Path('Primate55')/p.relative_to(stage).with_name('phi.tsv')),h[j]+'\n'+'\n'.join(values)+'\n')
    import re
    page=(source/'README.md').read_text()
    page=page.replace('[Results ZIP](results/Primate55.zip) · ','').replace('](results/','](').replace('.png)', '.svg)')
    page=re.sub(r'\]\(([a-zA-Z_.0-9]+\.py)\)',r'](code/\1)',page)
    page=re.sub(r'\]\(([a-zA-Z_.0-9]+\.tsv)\)',lambda m:']('+('' if m[1]=='methods.tsv' else 'inputs/')+m[1]+')',page)
    for p in sorted(source.glob('*.py'))+[source/'reproduce.sh']:
        z.write(p,'Primate55/code/'+p.name)
    z.writestr('Primate55/README.md',page)
    checksum_lines=[]
    for entry in sorted(z.namelist()):
        checksum_lines.append(hashlib.sha256(z.read(entry)).hexdigest()+'  '+entry.split('/',1)[1])
    z.writestr('Primate55/SHA256SUMS','\n'.join(checksum_lines)+'\n')
with zipfile.ZipFile(out/'Primate55.zip') as z:
    assert len(z.namelist())==len(set(z.namelist()))
    assert sum(p.endswith('/alignment.fa') for p in z.namelist())==22
    assert sum(p.endswith('/draws.nwk') for p in z.namelist())==20
    assert sum(p.endswith('/phi.tsv') for p in z.namelist())==8
    assert z.testzip() is None
    print("Verified",len(z.namelist()),"files in zip")
assert (out/'Primate55.zip').stat().st_size<49000000
with open(out/'SHA256SUMS','w') as listing:
    for file in sorted(out.rglob('*')):
        if file.is_file() and file.name!='SHA256SUMS':
            print(digest(file),file.relative_to(out),sep='  ',file=listing)
            if file.stat().st_size>500000:print(file, file.stat().st_size,digest(file))

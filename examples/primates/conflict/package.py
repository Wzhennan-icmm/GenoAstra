#!/usr/bin/env python3
"""Publish small, auditable tables, plots and size-bounded replication archives."""
from pathlib import Path
import sys,zipfile,hashlib,shutil,gzip
from conflict_trees import read,write
root,out=map(Path,sys.argv[1:3])
sampled='--sampled' in sys.argv
nfull=4 if sampled else 8
out.mkdir(exist_ok=True,parents=True)
def copy(p,t):
    t.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(p,t)
def archive(name,paths):
    p=out/(name+'.zip')
    digests=[]
    with zipfile.ZipFile(p,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for f in sorted(paths):
            label='PrimateConflict/'+f.relative_to(root).as_posix()
            z.write(f,label)
            digests.append(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+label)
        z.writestr('PrimateConflict/'+name+'.sha256','\n'.join(digests)+'\n')
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        assert len(z.namelist())==len(set(z.namelist()))
        for row in digests:
            h,f=row.split('  ',1)
            assert hashlib.sha256(z.read(f)).hexdigest()==h
    print('ARCHIVE',name,len(paths),p.stat().st_size,flush=True)
    assert p.stat().st_size<90*1024**2
main=[];model={};hold=[]
for p in root.rglob('*'):
    if not p.is_file():continue
    f=p.relative_to(root);u=f.parts
    if u[0]=='figures':
        copy(p,out/f);continue
    if u[0]=='models' and u[2]=='fit':
        if p.name=='out.mcmc.txt.gz':
            k=u[3] if u[1]!='extra' else u[3]+'_extra'
            model.setdefault(k,[]).append(p)
            continue
        if p.name not in ('bpp.ctl','loci.phy','imap.txt'):continue
    if u[0]=='replicate':
        hold.append(p)
    else:main.append(p)
    if u[0]=='tables' or (u[0] in ('local','global','models') and ('report' in u or len(u)==2) and p.suffix=='.tsv') or (u[0]=='flow' and p.name in ('primary.tsv','sensitivity.tsv','quartets.tsv','alternatives.tsv','summary.tsv')) or (u[0]=='data' and (p.name in ('taxa.tsv','summary.tsv','sources.tsv'))) or (u[0] in ('trees','replicate') and p.name in ('concat.nwk','astral.nwk','astral_sh50.nwk','rf.tsv','concordance.tsv')):
        copy(p,out/f)
assert len(read(root/'tables/datasets.tsv'))==9
assert len(read(root/'models/extra/report/network.tsv'))==4
assert len(read(root/'models/followup/report/network.tsv'))==8
assert len(read(root/'local/extended/report/summary.tsv'))==8
assert len(read(root/'tables/replication.tsv'))==4
assert len(read(root/'tables/concordant_tests.tsv'))==28
assert len(read(root/'local/comparison.tsv'))==68
assert len(read(root/'global/comparison.tsv'))==(3 if sampled else 6)
assert len(read(root/'models/long/report/network.tsv'))==13
assert len(read(root/'models/initial/report/network.tsv'))==16
assert len([p for p in main if p.name=='bpp.ctl'])==72*2+56+nfull+32+132
assert len([p for p in main if p.name=='trees.nwk.gz'])==72*2+56+nfull+32
assert len(model)==9 and sum(map(len,model.values()))==132
for label in ('tree','sharing','diagnostics'):
    for ext in ('.png','.svg','.pdf'):assert (out/'figures'/(label+ext)).stat().st_size>8000
def full_panel(p):
    return p.relative_to(root).parts[0]=='global' or p.name in ('scaffold55.nwk','shared_splits.tsv')
archive('PrimateConflict',[p for p in main if not full_panel(p)])
archive('FullPanel',[p for p in main if full_panel(p)])
archive('HoldoutTrees',hold)
# Full diagnostics above were computed before any thinning. Store 1:50 for plotting
# and a manifest of the original streams. Full replay uses the supplied controls.
preview=[];raw=[]
for name,files in sorted(model.items()):
    for p in sorted(files):
        f=p.relative_to(root)
        target=p.with_name('every50.tsv.gz')
        with gzip.open(p,'rb') as s:
            first=next(s)
            rows=s.readlines()
        assert len(rows)=={'initial':20000,'long':80000,'extra':200000,'followup':80000}[f.parts[1]]
        target.write_bytes(gzip.compress(first+b''.join(rows[49::50]),mtime=0))
        preview.append(target)
        raw.append([f.as_posix(),len(rows),hashlib.sha256(p.read_bytes()).hexdigest(),hashlib.sha256(first+b''.join(rows)).hexdigest()])
write(out/'tables/traces.tsv','file draws gzip_SHA256 text_SHA256',raw)
archive('A00_plot_samples',preview)
with (out/'SHA256SUMS').open('w') as g:
    for p in sorted(out.rglob('*')):
        if p.is_file() and p.name!='SHA256SUMS':
            print(hashlib.sha256(p.read_bytes()).hexdigest(),p.relative_to(out).as_posix(),sep='  ',file=g)
print('PASS publication',len(main),len(hold),len(model))

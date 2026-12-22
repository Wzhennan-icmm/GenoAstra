#!/usr/bin/env python3
"""Assemble the public analysis bundle after all stages finish. No raw assemblies."""
from pathlib import Path
import hashlib,csv,shutil,zipfile,sys
from map import inventory
from score import ct
def archive(dst,srcs):
    with zipfile.ZipFile(dst,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for src in srcs:
            for f in sorted(Path(src).rglob('*')):
                if f.is_file():
                    zi=zipfile.ZipInfo(str(f))
                    zi.compress_type=zipfile.ZIP_DEFLATED
                    z.writestr(zi,f.read_bytes())
    with zipfile.ZipFile(dst) as z:assert not z.testzip()
    assert dst.stat().st_size<89*2**20
def package(out):
    (out/'tables').mkdir(exist_ok=True,parents=True);t=out/'tables'
    inv=inventory()
    v=[];classes={}
    for g in ['bab','ape']:
        for z in ['data','matched']:
            d=Path(z)/g
            for nm in ['filters','verified','chromosomes']:
                shutil.copy(d/(nm+'.tsv'),t/(z+'_'+g+'_'+nm+'.tsv'))
            loc=ct.read(d/'loci.tsv')
            assert min(int(r['gap_to_old_bp']) for r in loc)>=10000
            assert min(int(r['comparisons_chained']) for r in loc)>=2
            assert sum(int(r['length']) for r in loc)==int(ct.read(d/'filters.tsv')[0]['columns'])
            for r in ct.read(d/'verified.tsv'):
                k=g,r['code']
                row=inv[k]
                assert r['accession']==row['accession']
                origin='external' if row['bytes']=='-' else ('exact' if all(r[m]==row[m] for m in ['bytes','md5','sha256']) else 'same_accession')
                if z=='matched':assert origin=='exact'
                if z=='data':
                    classes[r['accession']]=origin
                    v.append([g,r['code'],r['species'],r['accession'],origin,r['bytes'],r['md5'],r['sha256'],r['url']])
            print('QC',z,g,len(loc),min(int(r['gap_to_old_bp']) for r in loc))
        archive(out/(g+'.zip'),[Path('data')/g,Path('matched')/g])
        shutil.copy(Path('count')/g/'by_chr.tsv',t/(g+'_quartet_chr.tsv'))
    assert [list(classes.values()).count(m) for m in ['exact','same_accession','external']]==[32,6,2]
    ct.write(t/'provenance.tsv','panel code taxon accession source bytes md5 sha256 url',v)
    for name in ['sites','siblings','scores','matched','count','cross']:
        for p in Path(name).glob('*.tsv'):shutil.copy(p,t)
    assert all((t/f).exists() for f in ['four_tip.tsv','neighborhood.tsv','four_tip_chromosomes.tsv'])
    archive(out/'networks.zip',['count','fits'])
    for fn in sorted(t.glob('*.tsv')):
        rows=ct.read(fn);assert len(rows)>0 and all(None not in r and None not in r.values() for r in rows)
    for p in sorted(out.rglob('*')):
        if p.is_file():print('RESULT',p,p.stat().st_size)
    with open(out/'SHA256SUMS','w') as fh:
        for f in sorted(out.rglob('*')):
            if f.is_file() and f.name!='SHA256SUMS':
                print(hashlib.sha256(f.read_bytes()).hexdigest(),str(f.relative_to(out)),sep='  ',file=fh)
if __name__=='__main__':package(Path(sys.argv[1]))

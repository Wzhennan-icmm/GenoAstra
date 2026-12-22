#!/usr/bin/env python3
"""Check the exact code set, NCBI digests and build per-panel results."""
import sys,csv,shutil,gzip
from pathlib import Path
base=Path(__file__).parent
def read(t):return list(csv.DictReader(open(base/t),delimiter='\t'))
name=sys.argv[1]
new=read("panel.tsv")
old=read("archive.tsv")
panel=old if name=='archive' else new
out=Path('collected');out.mkdir(exist_ok=True)
target=Path("result");target.mkdir(exist_ok=True)
source=Path("processed")
reports={x['accession']:x for x in read('ncbi.tsv')}
qc="code accession size md5 raw candidate_unique eligible blocks chained reverse".split()
with open(target/'mapping.tsv','w') as table:
    print(*qc,file=table,sep='\t')
    for a,b,item in zip(new,old,panel):
        code=item['code']
        assert code==b['code']==a['code'] and a["species"]==b["species"]
        folder=Path("replacement") if name=='archive' and a['accession']!=b['accession'] else source
        if code=='Hsap' and folder==source:folder=source/'collected'
        info=(folder/(code+'.qc')).read_text().strip().split()
        r=reports[item['accession']]
        assert info[0]==code and len(info)==9 and r["organism"].startswith(item["species"].replace("_"," "))
        print(code,item['accession'],*info[1:],file=table,sep='\t')
        for ext in ('.anchors.tsv','.blocks.tsv','.fa','.qc'):
            p=folder/(code+ext)
            shutil.copyfile(p,out/p.name)
if name=='archive':
    import runpy
    runpy.run_path(str(base/'restrict.py'))
    with open(target/'mapping.tsv','w') as table:
        print(*qc,file=table,sep='\t')
        for item in panel:
            code=item["code"]
            info=(out/(code+'.qc')).read_text().split()
            print(code,item['accession'],*info[1:],file=table,sep='\t')
for kind in ('anchors','blocks'):
    with gzip.open(target/(kind+'.tsv.gz'),'wt') as o:
        for i,row in enumerate(panel):
            with open(out/(row['code']+'.'+kind+'.tsv')) as fi:
                header=next(fi)
                if i==0:o.write('code\t'+header)
                for line in fi:o.write(row['code']+'\t'+line)
print((target/'mapping.tsv').read_text(),flush=True)

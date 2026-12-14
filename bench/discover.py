import concurrent.futures as cf
from pathlib import Path
import re,subprocess,hashlib,json,gzip,sys
species={"Osat":"oryza_sativa","Oruf":"oryza_rufipogon","Oniv":"oryza_nivara","Obar":"oryza_barthii","Ogla":"oryza_glaberrima","Oglu":"oryza_glumipatula","Omer":"oryza_meridionalis","Opun":"oryza_punctata","Obra":"oryza_brachyantha","Lper":"leersia_perrieri"}
def get(url,out=None):
    cmd=['curl','-fsSL','--connect-timeout','15','--max-time','350' if out else '35','--retry','2' if out else '0',url]
    if out: cmd+=['-o',str(out)]
    r=subprocess.run(cmd,check=True,stdout=subprocess.PIPE)
    return r.stdout.decode()
def obtain(item):
    a,db=item
    Path('ref').mkdir(exist_ok=True)
    out=Path('ref',a+'.fa.gz')
    for rel in [62,61,60,59]:
        root=f'https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-{rel}/fasta/{db}/dna/'
        try:
            link=next(iter(re.findall(r'href="([^"/]+\.dna\.toplevel\.fa\.gz)"',get(root))))
            url=root+link
            print("FILE",a,url,flush=True)
            get(url,out)
            heads=[]
            with gzip.open(out,'rb') as f:
                for l in f:
                    if l.startswith(b'>'): heads.append(l.strip().decode())
            with out.open('rb') as f: checksum=hashlib.file_digest(f,'sha256').hexdigest()
            meta=dict(assembly=a,species=db,url=url,sha256=checksum,nseq=len(heads),size=out.stat().st_size)
            print('META',json.dumps(meta),flush=True)
            print("HEAD",a,heads[:14],heads[-1],flush=True)
            Path('ref',a+'.json').write_text(json.dumps(meta,indent=2)+'\n')
            return True
        except Exception as exc: print("MISS",a,rel,str(exc),flush=True)
    return False
with cf.ThreadPoolExecutor(5) as pool:
    results=list(pool.map(obtain,species.items()))
print('FOUND',sum(results),flush=True)
if not all(results):sys.exit(1)

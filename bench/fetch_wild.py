import re,json,sys,gzip,hashlib,subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
mats={'Oaus':'GCA_048176765.1','Omey':'GCA_047899645.1','NH281':'GCA_051998355.1','NH271':'GCA_051998515.1','CW09':'GCA_051998715.1','OgluRS3':'GCA_000576495.2','South2':'GWHESRB00000000'}
def curl(url,p=None):
    cmd=['curl','-fsSL','--retry','2','--connect-timeout','20','--max-time','310',url]
    if p:cmd+=['-o',str(p)]
    return subprocess.check_output(cmd)
def fetch(k):
    ac=mats[k]
    dst=Path('added')/(k+'.fa.gz')
    if k=='South2':
        url='https://download.cncb.ac.cn/gwh/Plants/Oryza_glumipatula_og%EF%BC%8C_GWHESRB00000000/GWHESRB00000000.genome.fasta.gz'
        import time
        for attempt in range(15):
            offset=dst.stat().st_size if dst.exists() else 0
            print("RESUME",offset,flush=True)
            p=subprocess.run(['curl','--http1.1','-fsSL','--connect-timeout','25','--max-time','210','-C','-',url,'-o',str(dst)])
            if p.returncode==0:break
            if p.returncode==33:break
            time.sleep(2)
        else:raise ValueError("Interrupted transfers")
        md5=None
    else:
        base='https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/'+'/'.join([ac[4:7],ac[7:10],ac[10:13]])+'/'
        link,=re.findall(r'href="('+re.escape(ac)+r'_[^"/]+/)"',curl(base).decode())
        url=base+link+link.rstrip('/')+'_genomic.fna.gz'
        md5,=[r.split()[0] for r in curl(base+link+'md5checksums.txt').decode().splitlines() if r.endswith('/'+url.rsplit('/',1)[1])]
        curl(url,dst)
        assert hashlib.file_digest(dst.open('rb'),'md5').hexdigest()==md5
    lens={}
    with gzip.open(dst,'rb') as f:
        for line in f:
            if line.startswith(b'>'):
                head=line.split()[0][1:].decode()
                assert head and head not in lens
                lens[head]=0
            else:lens[head]+=len(line.strip())
    assert 700e6<=sum(lens.values())<1100e6 and len(lens)>=12
    if k=='South2':assert sum(lens.values())==393766780
    meta=curl(base+link+link.rstrip('/')+'_assembly_report.txt').decode()
    assert ac in meta
    expected={r.split('\t')[4]:int(r.split('\t')[8]) for r in meta.splitlines() if r and not r.startswith('#')}
    print('LENGTHS',k,sum(lens.values()),sum(expected.values()),len(lens),len(expected),flush=True)
    assert expected==lens
    assert sum(v for a,v in lens.items() if a!='CP157865.1')=={'Oaus':945913317,'Omey':789124293}[k]
    print('REPORT',k,[r.split('\t')[0:4]+[r.split('\t')[8]] for r in meta.splitlines() if r and not r.startswith('#') and 'assembled-molecule' in r],flush=True)
    j=dict(code=k,accession=ac,url=url,archive_md5=md5,archive_sha256=hashlib.file_digest(dst.open('rb'),'sha256').hexdigest(),bp=sum(lens.values()),records=len(lens),largest12=sum(sorted(lens.values(),reverse=True)[:12]),longest=sorted(lens.items(),key=lambda u:-u[1])[:12])
    print("RECORD",json.dumps(j),flush=True)
    (dst.parent/(k+'.json')).write_text(json.dumps(j,indent=2))
def attempt(k):
    try:fetch(k)
    except Exception as ex:
        import traceback
        traceback.print_exc()
        print("UNAVAILABLE",k,repr(ex)[:220],flush=True)
Path('added').mkdir(exist_ok=True)
with ThreadPoolExecutor(3) as pool:list(pool.map(attempt,sys.argv[1:] or ['South2','NH281','NH271','CW09','OgluRS3']))

import re,json,sys,gzip,hashlib,subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
mats={'NH281':'GCA_051998355.1','NH271':'GCA_051998515.1','CW09':'GCA_051998715.1','OgluRS3':'GCA_000576495.2','South2':'GWHESRB00000000'}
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
        def part(a,b):
            f=dst.with_suffix('.chunk'+str(a))
            for i in range(4):
                rec=subprocess.run(['curl','-fsSL','--http1.1','-D','-','--connect-timeout','15','--max-time','65','-r',str(a)+'-'+str(b),url,'-o',str(f)],stdout=subprocess.PIPE)
                header=rec.stdout.decode(errors='ignore')
                m=re.search('content-range: bytes (\\d+)-(\\d+)/(\\d+)',header,re.I)
                if not rec.returncode and m and (int(m[1]),int(m[2]))==(a,b) and f.stat().st_size==b-a+1:
                    print("RANGE",a,b,flush=True)
                    return f,int(m[3])
                if not rec.returncode and not m:raise ValueError('Range not available')
                time.sleep(i+1)
            raise ValueError('Could not retrieve chunk '+str(a))
        size=1024*1024
        f,total=part(0,size-1)
        print('RANGE total',total)
        assert 100e6<total<200e6
        with dst.open('wb') as out, ThreadPoolExecutor(3) as pool:
            out.write(f.read_bytes())
            for path,n in pool.map(lambda a:part(a,min(a+size,total)-1),range(size,total,size)):
                assert n==total
                out.write(path.read_bytes())
        assert dst.stat().st_size==total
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
    assert 250e6<=sum(lens.values())<600e6 and len(lens)>=12
    if k=='South2':assert sum(lens.values())==393766780
    j=dict(code=k,accession=ac,url=url,archive_md5=md5,archive_sha256=hashlib.file_digest(dst.open('rb'),'sha256').hexdigest(),bp=sum(lens.values()),records=len(lens),largest12=sum(sorted(lens.values(),reverse=True)[:12]),longest=sorted(lens.items(),key=lambda u:-u[1])[:12])
    print("RECORD",json.dumps(j),flush=True)
    (dst.parent/(k+'.json')).write_text(json.dumps(j,indent=2))
def attempt(k):
    try:fetch(k)
    except Exception as ex:print("UNAVAILABLE",k,repr(ex)[:220],flush=True)
Path('added').mkdir(exist_ok=True)
with ThreadPoolExecutor(3) as pool:list(pool.map(attempt,sys.argv[1:] or ['South2','NH281','NH271','CW09','OgluRS3']))

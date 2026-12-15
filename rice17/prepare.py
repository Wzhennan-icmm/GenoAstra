"""Normalize nuclear IDs without changing sequence order/line wrapping in the baseline."""
import json,hashlib,subprocess,sys,concurrent.futures as cf,os
from pathlib import Path
meta=json.loads(Path(__file__).with_name('sources.json').read_text())
def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()
def prep(name,full):
    info=meta[name]
    path=Path("ref",info.get("file",name)+".fa.gz")
    if not path.is_file():
        path.parent.mkdir(exist_ok=True)
        subprocess.run(['curl','--retry','3','-fLsS',info['url'],'-o',str(path)],check=True)
    assert sha(path)==info['sha256'],name
    alias=info.get('aliases',{})
    ns={str(i) for i in range(1,13)}
    out=Path('nuclear',name+'.fa')
    extra=Path('full',name+'.fa')
    out.parent.mkdir(exist_ok=True)
    extra.parent.mkdir(exist_ok=True)
    lens={}
    source={}
    with out.open("wb") as dest, (extra if full and info['nseq']>12 else Path(os.devnull)).open('wb') as allfa:
        with subprocess.Popen(['gzip','-dc',str(path)],stdout=subprocess.PIPE) as stream:
            carry=b''
            while True:
                buf=stream.stdout.read(2**22)
                entries=(carry+buf).split(b'>')
                carry=entries.pop() if buf else b''
                for rec in entries:
                    if not rec:continue
                    hdr,seq=rec.split(b'\n',1)
                    raw=hdr.split()[0].decode()
                    key=alias.get(raw,raw)
                    assert key not in lens and key
                    seq=seq.upper().replace(b'\r',b'')
                    if not seq.endswith(b'\n'):seq+=b'\n'
                    lens[key]=len(seq)-seq.count(b'\n')
                    source[key]=raw
                    header=b'>'+key.encode()+b'\n'
                    if key in ns:
                        dest.write(header);dest.write(seq)
                    if full and info["nseq"]>12:
                        allfa.write(header);allfa.write(seq)
                if not buf:break
            assert stream.wait()==0
    assert len(lens)==info['nseq'] and ns<=lens.keys() and min(lens[k] for k in ns)>1000000,(name,len(lens))
    digest=sha(out)
    if info.get("nuclear_sha256"):
        assert digest==info["nuclear_sha256"],(name,digest)
    bp=sum(lens[k] for k in ns)
    if "nuclear_bp" in info:assert bp==info['nuclear_bp'],(name,bp)
    print('NUCLEAR',name,bp,digest,flush=True)
    rows=[(name,str(i),str(lens[str(i)])) for i in range(1,13)]
    return rows,[r+(source[r[1]],info['accession'],digest) for r in rows]
if __name__=='__main__':
    names=[x for x in sys.argv[1:] if x!='--full'] or list(meta)
    with cf.ThreadPoolExecutor(3) as pool:
        results=list(pool.map(lambda n:prep(n,'--full' in sys.argv),names))
    for index,filename,hdr in [(0,'nuclear.tsv','id chromosome length'),(1,'aliases.tsv','id chromosome length original_id accession nuclear_sha256')]:
        with open(filename,'w') as f:
            print(*hdr.split(),sep='\t',file=f)
            for result in results:
                for row in result[index]:print(*row,sep='\t',file=f)

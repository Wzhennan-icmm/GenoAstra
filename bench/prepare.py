"""Fetch checksum-pinned toplevel FASTAs, normalize the 12 nuclear chromosome IDs."""
from pathlib import Path
import json,hashlib,subprocess,gzip,sys,concurrent.futures as cf
meta=json.loads(Path(__file__).with_name("sources.json").read_text())
def sha(p):
    with p.open("rb") as f: return hashlib.file_digest(f,'sha256').hexdigest()
def prepare(a,full=False):
    m=meta[a]
    p=Path("ref",a+".fa.gz")
    p.parent.mkdir(exist_ok=True)
    if not p.exists():
        subprocess.run(["curl","-fsSL","--connect-timeout","30","--max-time","420","--retry","3",m["url"],"-o",str(p)],check=True)
    if sha(p)!=m["sha256"]:raise ValueError("Archive checksum mismatch for "+a)
    out=Path("input" if full else "nuclear",a+".fa")
    out.parent.mkdir(exist_ok=True)
    main={str(i) for i in range(1,13)}
    lens={}
    with gzip.open(p,"rb") as f,out.open("wb") as o:
        for line in f:
            if line.startswith(b'>'):
                key=line[1:].split()[0].decode()
                name=m.get('aliases',{}).get(key,key)
                if name in lens: raise ValueError("Duplicate FASTA record "+name)
                lens[name]=0
                keep=full or name in main
                if keep:o.write(('>'+name+'\n').encode())
            else:
                data=line.strip().upper()
                lens[name]+=len(data)
                if keep:o.write(data+b'\n')
    assert len(lens)==m['nseq'] and main<=lens.keys() and min(lens[x] for x in main)>1000000
    print("SIZES",a,sha(out),sum(lens.values()),*(lens[str(i)] for i in range(1,13)),flush=True)
if __name__=='__main__':
    names=[s for s in sys.argv[1:] if s!='--full'] or list(meta)
    with cf.ThreadPoolExecutor(4) as pool:
        list(pool.map(lambda x:prepare(x,'--full' in sys.argv),names))

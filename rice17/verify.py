import gzip, json, hashlib, concurrent.futures as cf
from pathlib import Path
meta=json.loads(Path("rice17/sources.json").read_text())
def verify(sp):
    row=meta[sp]
    path=Path("ref", row.get("file",sp)+".fa.gz")
    with path.open("rb") as f:
        assert hashlib.file_digest(f,"sha256").hexdigest()==row["sha256"],sp
    print("VERIFIED",sp,row["accession"])
    if "primary" in row:
        with gzip.open(path,"rb") as f:
            for s in f:
                if s.startswith(b">") and s[1:].split()[0].decode() in row["primary"]:
                    print("HEADER "+sp+" "+s.decode().strip())
with cf.ThreadPoolExecutor(4) as pool:
    list(pool.map(verify,meta))

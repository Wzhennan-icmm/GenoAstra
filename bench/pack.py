"""Collect analysis output and print a checksummed, compressed copy of the result tables."""
import io,zipfile,hashlib,base64,sys
from pathlib import Path
z=io.BytesIO()
with zipfile.ZipFile(z,'w',zipfile.ZIP_DEFLATED,compresslevel=9) as out:
    for pat in sys.argv[1:]:
        for path in sorted(Path('.').glob(pat)):
            if path.is_file():out.write(path)
raw=z.getvalue()
print('BUNDLE',len(raw),hashlib.sha256(raw).hexdigest())
value=base64.b64encode(raw).decode()
for i in range(0,len(value),6500):print('PART',i,value[i:i+6500])

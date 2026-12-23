#!/usr/bin/env python3
"""Mixed, disjoint and consecutive keys exercise progress in the 9-way join."""
import tempfile, pathlib, subprocess,struct
with tempfile.TemporaryDirectory() as d:
    names=[]
    for i in range(9):
        f=pathlib.Path(d)/str(i)
        keys=[i+1,12,13,14+i,25,40-i]
        f.write_bytes(b''.join(struct.pack('<QII',k,i+1,(k+i)|((i%2)<<31)) for k in keys))
        names.append(f)
    subprocess.run([pathlib.Path('join').resolve(),*names],cwd=d,check=True,timeout=5)
    rows=list(struct.iter_unpack('<Q18I',(pathlib.Path(d)/'shared.bin').read_bytes()))
    assert [r[0] for r in rows]==[12,13,25] and all(r[1:10]==tuple(range(1,10)) for r in rows)
    for r in rows:
        assert all((x>>31)==i%2 and (x&0x7fffffff)==r[0]+i for i,x in enumerate(r[10:]))

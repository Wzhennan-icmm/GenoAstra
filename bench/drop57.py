"""Refit matched panels with and without old window 57, holding all other columns fixed."""
from pathlib import Path
import shutil,csv,sys,subprocess,re
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,str(Path('scripts').resolve()))
import mumsyn as m
from extend import branch
def run(design):
    src=Path("extension/old")/design
    dst=Path("old_without_57")/design
    dst.mkdir(exist_ok=False,parents=True)
    allparts=re.findall(r'charset\s+(\w+)\s*=\s*(\d+)-(\d+);',(src/'partitions.nex').read_text())
    keep=[(k,int(a)-1,int(b)) for k,a,b in allparts if k!='locus_0057']
    assert len(keep)==30 and len(allparts)==31
    recs=[(n,''.join(s[a:b] for k,a,b in keep)) for n,s in m.read_fasta_str(src/'concat.aln.fa')]
    assert len(recs[0][1])==33558-1023
    m.write_fasta(dst/'concat.aln.fa',recs)
    with (dst/'partitions.nex').open('w') as f:
        pos=0
        print('#nexus\nbegin sets;',file=f)
        for k,a,b in keep:
            print('  charset %s = %d-%d;'%(k,pos+1,pos+b-a),file=f)
            pos+=b-a
        print('end;',file=f)
    cmd=[shutil.which("iqtree2") or shutil.which("iqtree"),"-s","concat.aln.fa","--prefix","ml","-T","1","-m","GTR+G","-B","1000","-o","Lper","--seed","37"]
    with (dst/'log').open('w') as f:
        subprocess.run(cmd,cwd=dst,check=True,stdout=f,stderr=subprocess.STDOUT)
    nw=(dst/'ml.treefile').read_text().strip()
    return dict(design=design,loci=30,tips=len(recs),sites=len(recs[0][1]),**branch(nw,[n for n,s in recs]),newick=nw)
with ThreadPoolExecutor(4) as pool:rows=list(pool.map(run,['control','added','replaced','combined']))
with Path('old_without_57/summary.tsv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
    w.writeheader();w.writerows(rows)
for r in rows:print('FIT',r['design'],r['topology'],r['ufboot'])

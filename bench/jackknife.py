"""Drop each reference chromosome in turn and refit the ML tree from scratch."""
import sys,shutil,subprocess,csv,re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
sys.path.insert(0,str(Path('scripts').resolve()))
import mumsyn as m
from extend import branch
def fits(pair):
    name,chrom=pair
    path=Path('data')/name
    d=Path('chromosome')/name/chrom
    d.mkdir(parents=True)
    coords={r['locus']:r['sequence'] for r in csv.DictReader((path/'loci.tsv').open(),delimiter='\t') if r['species']=='Osat'}
    assert chrom in set(coords.values())
    raw=re.findall(r'charset\s+(\w+)\s*=\s*(\d+)-(\d+);',(path/'partitions.nex').read_text())
    parts=[(int(a)-1,int(b)) for k,a,b in raw if coords[k]!=chrom]
    assert len(coords)==len(raw) and len(parts)<len(raw)
    seq=[(n,''.join(s[a:b] for a,b in parts)) for n,s in m.read_fasta_str(path/'concat.aln.fa')]
    m.write_fasta(d/'subset.fa',seq)
    exe=shutil.which('iqtree2') or shutil.which('iqtree')
    cmd=[exe,'-s','subset.fa','--prefix','ml','-T','1','-m','GTR+G','-o','Lper','--seed','37']
    with (d/'out').open('w') as f:
        subprocess.run(cmd,cwd=d,stdout=f,stderr=subprocess.STDOUT,check=True)
    nw=(d/'ml.treefile').read_text().strip()
    result=dict(panel=name,dropped_chromosome=chrom,loci_dropped=len(raw)-len(parts),loci_kept=len(parts),
                sites=len(seq[0][1]),topology=branch(nw,[n for n,s in seq])['topology'],newick=nw)
    print('DROP',name,chrom,result['topology'],flush=True)
    return result
jobs=[]
for name in ['synteny','flanked','strict']:
    chroms={r['sequence'] for r in csv.DictReader((Path('data')/name/'loci.tsv').open(),delimiter='\t') if r['species']=='Osat'}
    jobs.extend((name,chrom) for chrom in sorted(chroms,key=int))
with ThreadPoolExecutor(4) as pool:rows=list(pool.map(fits,jobs))
with Path('chromosome/jackknife.tsv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
    w.writeheader();w.writerows(rows)

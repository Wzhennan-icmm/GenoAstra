"""Two chromosome-stratified nonoverlapping halves of the expanded loci, assigned without reading trees."""
from pathlib import Path
from collections import defaultdict,Counter
from types import SimpleNamespace
import csv,hashlib,sys
import lineages as b

def split(d,root):
    blocks,seq=b.read_data(SimpleNamespace(fasta=d/'concat.aln.fa',partitions=d/'partitions.nex',ids=None))
    by=defaultdict(list)
    with (d/'coords.tsv').open() as f:
        rows=csv.DictReader(f,delimiter='\t')
        for r in rows:
            if r['species']=='Osat':
                by[int(r['sequence'])].append((int(r['start']),r['locus']))
    assert len(by)==12 and len(blocks)==sum(map(len,by.values()))
    counts=[0,0]
    assignments={}
    report=[]
    for chrom,v in sorted(by.items()):
        # Alternate nearby positions within chromosome. For odd counts put extra
        # on smaller half; for ties use a deterministic chromosome hash.
        first=int(counts[1]<counts[0]) if counts[0]!=counts[1] else hashlib.sha256(('rice-17-replication-36-'+str(chrom)).encode()).digest()[0]%2
        for i,(start,name) in enumerate(sorted(v)):
            idx=(first+i)%2
            counts[idx]+=1
            assignments[name]=idx
            report.append((name,chrom,start,'AB'[idx]))
    assert abs(counts[0]-counts[1])<=1 and len(assignments)==len(blocks)
    root.mkdir(exist_ok=True,parents=True)
    b.table(root/'halves.tsv','locus ref_chr ref_start half',report)
    for idx in range(2):
        files=root/('half'+'AB'[idx])
        files.mkdir(parents=True,exist_ok=True)
        parts=['#nexus','begin sets;']
        coords=[]
        start=1
        for name,lo,hi,v in blocks:
            if assignments[name]!=idx:continue
            end=start+hi-lo-1
            parts.append(f'  charset {name} = {start}-{end};')
            start=end+1
            coords.append((lo,hi))
        (files/'partitions.nex').write_bytes(('\n'.join(parts+['end;',''])).encode())
        with (files/'concat.aln.fa').open('wb') as w:
            for sample in b.NAMES:
                fragment=''.join(seq[sample][lo:hi] for lo,hi in coords)
                assert len(fragment)==start-1
                w.write(('>'+sample+'\n'+fragment+'\n').encode())
        print('HALF',files.name,len(coords),start-1,b.sha(files/'concat.aln.fa'))
if __name__=='__main__':split(Path(sys.argv[1]),Path(sys.argv[2]))

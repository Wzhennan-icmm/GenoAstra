"""Prepare the five-mammal independent screen from the verified strict intervals."""
import sys, csv
from pathlib import Path

def fasta(path):
    records = {}
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            key = line[1:].split()[0]
            assert key not in records
            records[key] = ''
        else:
            records[key] += line.strip().upper()
    return records

if __name__ == "__main__":
    target = sys.argv[1]
    root = Path('verified/run/phylo/loci')
    manifest = list(csv.DictReader(open('verified/check/intervals.tsv'), delimiter='\t'))
    assert len(manifest) == 250
    if target == "hg38":
        for row in manifest:
            print('SPAN', *(row[k] for k in ('locus','species','start','end','strand','length')))
    with open('queries.fa','w') as out:
        for path in sorted(root.glob('locus_????.fa')):
            recs = fasta(path)
            assert len(recs) == 5
            for src, seq in recs.items():
                if target in ('hg38',src) or src == 'hg38':
                    print('>'+path.stem+'-'+src, seq, sep='\n', file=out)
        if target == 'mm39':
            for src, seq in fasta(Path('old/initial/loci/locus_0003.fa')).items():
                if src in ('mm39','hg38'):
                    print('>control-'+src,seq,sep='\n',file=out)
    assert len(fasta(Path('queries.fa'))) == {'hg38':250,'mm39':102}.get(target,100)
